//************************************************************************************//
// Zeltron++: A particle-in-cell code to explore relativistic plasma astrophysics
// Copyright (C) 2024 Benoit Cerutti (IPAG/CNRS) and contributors (see AUTHORS file)
// Licensed under CeCILL 2.1 License, see LICENSE for more information
//************************************************************************************//

#include "setups/bondi.hpp"

using namespace constants;

//************************************************************************************//
// The constructor
//************************************************************************************//
Bondi::Bondi(const Grid *mygrid, Mpi *mpi, Fields *myfields, Analysis *myanalysis) : Setup(mygrid, mpi, myfields, myanalysis)
{

    // Load boundary conditions
    BoundaryConditions bc = this->bc;

    // Define default boundary conditions for the Wald setup
    // Fields
    if (bc.fields_xmin == 0) this->bc.fields_xmin = 3; // zero-gradient
    if (bc.fields_xmax == 0) this->bc.fields_xmax = 6; // anchored
    if (bc.fields_ymin == 0) this->bc.fields_ymin = 5; // Axis
    if (bc.fields_ymax == 0) this->bc.fields_ymax = 5; // Axis
    if (bc.fields_zmin == 0) this->bc.fields_zmin = 1; // Periodic
    if (bc.fields_zmax == 0) this->bc.fields_zmax = 1; // Periodic
    // Particles
    if (bc.particles_xmin == 0) this->bc.particles_xmin = 3; // Absorbing
    if (bc.particles_xmax == 0) this->bc.particles_xmax = 4; // Damping
    if (bc.particles_ymin == 0) this->bc.particles_ymin = 2; // Reflective
    if (bc.particles_ymax == 0) this->bc.particles_ymax = 2; // Reflective
    if (bc.particles_zmin == 0) this->bc.particles_zmin = 1; // Periodic
    if (bc.particles_zmax == 0) this->bc.particles_zmax = 1; // Periodic
    
    // Define the fiducial Goldreich-Julian density
    double nGJ = this->B0 * params.spin / (2.0 * pi * e);
    this->ninj = this->n0;

    // Allocate the injected particle array
    int Ninj_max = (mpi->NCYp * mpi->NCZp) * params.PPC;
    this->m_injected_particles = ZeltronParticleArray<double>("injected_particles", Ninj_max, 8);

    // Injection layer boundaries
    this->rinj_maxi = params.xmax - params.damping_thickness * (params.xmax - params.xmin);
    this->rinj_mini = this->rinj_maxi - c * m_grid->get_dt();
    this->thinj_maxi = params.ymax - 0.013 * pi;
    this->thinj_mini = params.ymin + 0.013 * pi;
    
}

//************************************************************************************//
// Define the particle species
//************************************************************************************//
std::vector<SpeciesConfig> Bondi::define_species()
{
    return {
        {"electrons", me                    , -e},
        {"ions"     , me * params.mass_ratio,  e}
    };
}

//************************************************************************************//
// Initialize the fields
//************************************************************************************//
void Bondi::set_fields()
{

    // Get the coordinate system
    auto coordinates = Metric::get_coordinates(params.coordinates);

    // Get black hole spin
    double spin = params.spin;

    // Calling the grid
    auto rgp    = m_grid->xgp; // r
    auto thgp   = m_grid->ygp; // theta
    auto phgp   = m_grid->zgp; // phi
    auto ryeep  = m_grid->xyeep;
    auto thyeep = m_grid->yyeep;
    auto phyeep = m_grid->zyeep;

    // Calling the fields
    auto Dr  = m_fields->m_Dx;
    auto Dth = m_fields->m_Dy;
    auto Dph = m_fields->m_Dz;
    auto Br  = m_fields->m_Bx;
    auto Bth = m_fields->m_By;
    auto Bph = m_fields->m_Bz;

    // Calling the initial field
    auto Dr0  = m_fields->m_Dx0;
    auto Dth0 = m_fields->m_Dy0;
    auto Dph0 = m_fields->m_Dz0;
    auto Br0  = m_fields->m_Bx0;
    auto Bth0 = m_fields->m_By0;
    auto Bph0 = m_fields->m_Bz0;

    // Calling the asymptotic magnetic field
    double B0 = this->B0;

    // Small number for computing derivatives
    double small = 1e-7;

    // Initialiazing the fields
    zeltron_for("initialize_Allfields", 0, m_mpi->size_x, 0, m_mpi->size_y, 0, m_mpi->size_z, KOKKOS_LAMBDA(int i, int j, int k) {

        // Compute B^i= 1/sqrt(h) * epsilon^ijk * dA_k/dx^j
        auto m1 = Metric::get_metric_elements(coordinates, rgp(i)  , thyeep(j), phyeep(k), spin); // i, j+1/2, k+1/2
        auto m2 = Metric::get_metric_elements(coordinates, ryeep(i), thgp(j)  , phyeep(k), spin); // i+1/2, j, k+1/2
        auto m3 = Metric::get_metric_elements(coordinates, ryeep(i), thyeep(j), phgp(k)  , spin); // i+1/2, j+1/2, k

        auto Aph_i_jhp_kh = get_Aph(coordinates, rgp(i)          , thyeep(j) + small, phyeep(k), spin);
        auto Aph_i_jhm_kh = get_Aph(coordinates, rgp(i)          , thyeep(j) - small, phyeep(k), spin);
        auto Aph_ihp_j_kh = get_Aph(coordinates, ryeep(i) + small, thgp(j)          , phyeep(k), spin);
        auto Aph_ihm_j_kh = get_Aph(coordinates, ryeep(i) - small, thgp(j)          , phyeep(k), spin);
        auto Ar_ih_jhp_k  = get_Ar (coordinates, ryeep(i)        , thyeep(j) + small, phgp(k)  , spin);
        auto Ar_ih_jhm_k  = get_Ar (coordinates, ryeep(i)        , thyeep(j) - small, phgp(k)  , spin);

        Br(i,j,k)  =   B0 * (Aph_i_jhp_kh - Aph_i_jhm_kh) / (m1.sqrt_h * 2.0 * small);
        Bth(i,j,k) = - B0 * (Aph_ihp_j_kh - Aph_ihm_j_kh) / (m2.sqrt_h * 2.0 * small);
        Bph(i,j,k) = - B0 * (Ar_ih_jhp_k  - Ar_ih_jhm_k ) / (m3.sqrt_h * 2.0 * small);

        // Compute E_i = dA_t/dx^i
        auto At_ihp_j_k = get_At(coordinates, ryeep(i) + small, thgp(j)          , phgp(k), spin);
        auto At_ihm_j_k = get_At(coordinates, ryeep(i) - small, thgp(j)          , phgp(k), spin);
        auto At_i_jhp_k = get_At(coordinates, rgp(i)          , thyeep(j) + small, phgp(k), spin);
        auto At_i_jhm_k = get_At(coordinates, rgp(i)          , thyeep(j) - small, phgp(k), spin);

        auto Er  = B0 * (At_ihp_j_k - At_ihm_j_k) / (2.0 * small);
        auto Eth = B0 * (At_i_jhp_k - At_i_jhm_k) / (2.0 * small);
        auto Eph = 0.0;

        // Then compute D_i = (E_i - sqrt(h) * epsilon_ijk * beta^j * B^k) / alpha
        auto m4 = Metric::get_metric_elements(coordinates, ryeep(i), thgp(j), phgp(k), spin); // i+1/2, j, k
        auto D_r = Er / m4.alpha;

        auto m5 = Metric::get_metric_elements(coordinates, rgp(i), thyeep(j), phgp(k), spin); // i, j+1/2, k
        auto Ar_i_jhp_k = get_Ar (coordinates, rgp(i), thyeep(j) + small, phgp(k), spin);
        auto Ar_i_jhm_k = get_Ar (coordinates, rgp(i), thyeep(j) - small, phgp(k), spin);
        auto Bph_i_jh_k = - B0 * (Ar_i_jhp_k  - Ar_i_jhm_k ) / (m5.sqrt_h * 2.0 * small);
        auto D_th = (Eth + m5.sqrt_h * m5.beta_x * Bph_i_jh_k) / m5.alpha;

        auto m6 = Metric::get_metric_elements(coordinates, rgp(i), thgp(j), phyeep(k), spin); // i, j, k+1/2
        auto Aph_ip_j_kh = get_Aph(coordinates, rgp(i) + small, thgp(j), phyeep(k), spin);
        auto Aph_im_j_kh = get_Aph(coordinates, rgp(i) - small, thgp(j), phyeep(k), spin);
        auto Bth_i_j_kh = - B0 * (Aph_ip_j_kh - Aph_im_j_kh) / (m6.sqrt_h * 2.0 * small);
        auto D_ph = (Eph - m6.sqrt_h * m6.beta_x * Bth_i_j_kh) / m6.alpha;

        // And then convert to D^i = h^ij * D_j
        // Compute first D_r at i, j, k+1/2
        auto At_ip_j_kh = get_At(coordinates, rgp(i) + small, thgp(j), phyeep(k), spin);
        auto At_im_j_kh = get_At(coordinates, rgp(i) - small, thgp(j), phyeep(k), spin);
        auto Er_i_j_kh  = B0 * (At_ip_j_kh - At_im_j_kh) / (2.0 * small);
        auto Dr_i_j_kh  = Er_i_j_kh / m6.alpha;

        // Then compute Dph at i+1/2, j, k
        auto Aph_ihp_j_k = get_Aph(coordinates, ryeep(i) + small, thgp(j), phgp(k), spin);
        auto Aph_ihm_j_k = get_Aph(coordinates, ryeep(i) - small, thgp(j), phgp(k), spin);
        auto Bth_ih_j_k  = - B0 * (Aph_ihp_j_k - Aph_ihm_j_k) / (m4.sqrt_h * 2.0 * small);
        auto Dph_ih_j_k  = (Eph - m4.sqrt_h * m4.beta_x * Bth_ih_j_k) / m4.alpha;
        
        // Compute D^i
        Dr(i,j,k)  = m4.hxx_inv * D_r  + m4.hxz_inv * Dph_ih_j_k;
        Dth(i,j,k) = m5.hyy_inv * D_th;
        Dph(i,j,k) = m6.hzz_inv * D_ph + m6.hxz_inv * Dr_i_j_kh;

        // Store the initial fields
        Dr0(i,j,k)  = Dr(i,j,k);
        Dth0(i,j,k) = Dth(i,j,k);
        Dph0(i,j,k) = Dph(i,j,k);
        Br0(i,j,k)  = Br(i,j,k);
        Bth0(i,j,k) = Bth(i,j,k);
        Bph0(i,j,k) = Bph(i,j,k);

    });

}

//************************************************************************************//
// Initialize the particles
//************************************************************************************//
void Bondi::set_particles(const std::map<std::string, Particles*> &species)
{

    // Get the coordinate system
    auto coordinates = Metric::get_coordinates(params.coordinates);

    // Get black hole spin
    double spin = params.spin;

    // Load PPC
    int PPC  = params.PPC;

    // Define the injection boundaries
    double xinj_min = params.xmin;
    double xinj_max = params.xmax;
    double yinj_min = this->thinj_mini;
    double yinj_max = this->thinj_maxi;
    double zinj_min = params.zmin;
    double zinj_max = params.zmax;

    // Calling the particles
    auto *m_electrons = species.at("electrons");
    auto *m_ions      = species.at("ions");
    auto electrons    = m_electrons->m_particles;
    auto ions         = m_ions->m_particles;

    //--------------------------------------------------------------------------------//
    // Initialize the particles
    //--------------------------------------------------------------------------------//
    // Spatial distribution: uniform
    m_electrons->m_distributions->spatial_uniform(electrons, m_electrons->m_NP, this->ninj, PPC, xinj_min, xinj_max, yinj_min, yinj_max, zinj_min, zinj_max, spin);
    
    // Put ions at the same position as electrons to ensure charge conservation initially
    Kokkos::deep_copy(ions, electrons);
    m_ions->m_NP = m_electrons->m_NP;

    // Momentum distribution: Maxwell-Juttner
    // Initialize the Maxwell-Juttner distribution for the electrons in FIDO's Lorentz frame (coordinate-based components)
    m_electrons->m_distributions->initialize_maxwell_juttner(this->theta);
    m_electrons->m_distributions->maxwell_juttner(electrons, m_electrons->m_NP);
    
    // Then generate the ion momenta in FIDO's Lorentz frame (coordinate-based components)
    m_ions->m_distributions->initialize_maxwell_juttner(this->theta / params.mass_ratio);
    m_ions->m_distributions->maxwell_juttner(ions, m_ions->m_NP);
    
    // Convert the particle momenta from coordinate-based to covariant components
    zeltron_for("electrons_covariant", 0, m_electrons->m_NP, KOKKOS_LAMBDA(int i) {
        Metric::coordinates_to_covariant(electrons(i, 0), electrons(i, 1), electrons(i, 2), electrons(i, 3), electrons(i, 4), electrons(i, 5), spin, coordinates);
    });

    zeltron_for("ions_covariant", 0, m_ions->m_NP, KOKKOS_LAMBDA(int i) {
        Metric::coordinates_to_covariant(ions(i, 0), ions(i, 1), ions(i, 2), ions(i, 3), ions(i, 4), ions(i, 5), spin, coordinates);
    });
    
}

//************************************************************************************//
// Inject particles
//************************************************************************************//
void Bondi::inject_particles(const double it, const std::map<std::string, Particles*> &species)
{

    // Get the coordinate system
    auto coordinates = Metric::get_coordinates(params.coordinates);

    // Get black hole spin
    double spin = params.spin;

    // Load PPC
    int PPC  = params.PPC;

    // Define the injection boundaries
    double xinj_min = this->rinj_mini;
    double xinj_max = this->rinj_maxi;
    double yinj_min = this->thinj_mini;
    double yinj_max = this->thinj_maxi;
    double zinj_min = params.zmin;
    double zinj_max = params.zmax;

    // Calling the particles
    auto *m_electrons = species.at("electrons");
    auto *m_ions      = species.at("ions");
    auto electrons    = m_electrons->m_particles;
    auto ions         = m_ions->m_particles;

    // Will contain the injected particle arrays
    auto injected_particles = this->m_injected_particles;

    // Initialize the number of injected particles
    int Ninj = 0;

    // First clean particles within the injection layer
    m_electrons->m_distributions->clean_injection(electrons, m_electrons->m_NP, xinj_min, xinj_max, yinj_min, yinj_max, zinj_min, zinj_max);
    m_ions->m_distributions->clean_injection(ions, m_ions->m_NP, xinj_min, xinj_max, yinj_min, yinj_max, zinj_min, zinj_max);
    
    //--------------------------------------------------------------------------------//
    // Inject new electrons
    //--------------------------------------------------------------------------------//
    m_electrons->m_distributions->spatial_uniform(injected_particles, Ninj, this->ninj, PPC, xinj_min, xinj_max, yinj_min, yinj_max, zinj_min, zinj_max);
    m_electrons->m_distributions->maxwell_juttner(injected_particles, Ninj);
    
    // Convert the particle momenta from coordinate-based to covariant components
    zeltron_for("electrons_covariant", 0, Ninj, KOKKOS_LAMBDA(int i) {
        Metric::coordinates_to_covariant(injected_particles(i, 0), injected_particles(i, 1), injected_particles(i, 2), injected_particles(i, 3), injected_particles(i, 4), injected_particles(i, 5), spin, coordinates);
    });
    
    // Then add the injected electrons to the main electron array
    m_electrons->add_injected_particles(injected_particles, Ninj);

    //--------------------------------------------------------------------------------//
    // Inject new ions at the same position as electrons to ensure charge conservation
    //--------------------------------------------------------------------------------//
    // No need to call spatial_uniform again, as the positions are already set by the electrons
    m_ions->m_distributions->maxwell_juttner(injected_particles, Ninj);

    // Convert the particle momenta from coordinate-based to covariant components
    zeltron_for("ions_covariant", 0, Ninj, KOKKOS_LAMBDA(int i) {
        Metric::coordinates_to_covariant(injected_particles(i, 0), injected_particles(i, 1), injected_particles(i, 2), injected_particles(i, 3), injected_particles(i, 4), injected_particles(i, 5), spin, coordinates);
    });

    // Then add the injected ions to the main ion array
    m_ions->add_injected_particles(injected_particles, Ninj);

}

//************************************************************************************//
// Customized boundary conditions for the EM fields
//************************************************************************************//
void Bondi::custom_boundariesE(const double it)
{
    


}

//************************************************************************************//

void Bondi::custom_boundariesB(const double it)
{
    


}

//************************************************************************************//
// Destructor
//************************************************************************************//
Bondi::~Bondi()
{

}