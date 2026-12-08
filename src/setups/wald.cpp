//************************************************************************************//
// Zeltron++: A particle-in-cell code to explore relativistic plasma astrophysics
// Copyright (C) 2024 Benoit Cerutti (IPAG/CNRS) and contributors (see AUTHORS file)
// Licensed under CeCILL 2.1 License, see LICENSE for more information
//************************************************************************************//

#include "setups/wald.hpp"

using namespace constants;

//************************************************************************************//
// The constructor
//************************************************************************************//
Wald::Wald(const Grid *mygrid, Mpi *mpi, Fields *myfields, Analysis *myanalysis) : Setup(mygrid, mpi, myfields, myanalysis)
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
    
    // Set the minimum plasma magnetization above which plasma injection is allowed
    this->sigma_inj = 0.25 * params.sigma0;

    // Set the minimum D.B product for plasma injection
    this->DdotB_inj = 0.001;

    // Define the fiducial electronic Goldreich-Julian density
    this->nGJ = this->B0 * params.spin / (4.0 * pi * e);
    
    // Set injection rate
    this->injection_rate = 1.0;

    // Allocate the injected particle array
    int Ninj_max = (mpi->NCXp * mpi->NCYp * mpi->NCZp) * params.PPC;
    this->m_injected_particles = ZeltronParticleArray<double>("injected_particles", Ninj_max, 8);

    // Allocate the total sigma array
    this->m_sigma_total = ZeltronArray3D<double>("sigma_total", mpi->size_x, mpi->size_y, mpi->size_z);

    // BH horizon radius
    double rh = 1.0 + sqrt(1.0 - params.spin * params.spin);

    // Injection layer boundaries
    this->rinj_maxi  = params.xmax - params.damping_thickness * (params.xmax - params.xmin);
    this->rinj_mini  = rh;
    this->thinj_maxi = params.ymax;
    this->thinj_mini = params.ymin;

    // Turn on the density diagnostic
    this->diagnostics.density = true;

}

//************************************************************************************//
// Define the particle species
//************************************************************************************//
std::vector<SpeciesConfig> Wald::define_species()
{
    return {
        {"electrons", me                    , -e},
        {"ions"     , me * params.mass_ratio,  e}
    };
}

//************************************************************************************//
// Initialize the fields
//************************************************************************************//
void Wald::set_fields()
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
void Wald::set_particles(const std::map<std::string, Particles*> &species)
{

    // Initialize with an empty magnetosphere
    auto *m_electrons = species.at("electrons");
    auto *m_ions      = species.at("ions");

    // Initialize the particle distributions for the injected particles
    m_electrons->m_distributions->initialize_maxwell_juttner(this->theta);
    m_ions->m_distributions->initialize_maxwell_juttner(this->theta / params.mass_ratio);

    m_electrons->m_NP = 0;
    m_ions->m_NP = 0;

}

//************************************************************************************//
// Inject particles
//************************************************************************************//
void Wald::inject_particles(const double it, const std::map<std::string, Particles*> &species)
{

    // Get the coordinate system
    auto coordinates = Metric::get_coordinates(params.coordinates);

    // Get grid types
    auto grid_type_x = Spacing::get_grid_type(params.grid_x);
    auto grid_type_y = Spacing::get_grid_type(params.grid_y);
    auto grid_type_z = Spacing::get_grid_type(params.grid_z);

    // Simulation dimension
    auto dim = m_mpi->dim;

    // Get black hole spin
    double spin = params.spin;

    // Load PPC
    int PPC  = params.PPC;

    // Load density
    auto n0 = this->n0;

    // Load asymptotic magnetic field
    auto B0 = this->B0;

    // ion-to-electron mass ratio
    auto mass_ratio = params.mass_ratio;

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

    // Calling the magnetic field
    auto Br  = m_fields->m_Bx;
    auto Bth = m_fields->m_By;
    auto Bph = m_fields->m_Bz;
    auto Dr  = m_fields->m_Dx;
    auto Dth = m_fields->m_Dy;
    auto Dph = m_fields->m_Dz;

    // Calling the grid
    auto rgp    = m_grid->xgp; // r
    auto thgp   = m_grid->ygp; // theta
    auto phgp   = m_grid->zgp; // phi

    // Load the grid spacing and time step
    auto dr  = m_grid->get_dx();
    auto dth = m_grid->get_dy();
    auto dph = m_grid->get_dz();
    auto dt  = m_grid->get_dt();

    // Will contain the injected particle arrays
    auto injected_particles = this->m_injected_particles;

    // Initialize the number of injected particles
    int Ninj = 0;

    // Injection rate
    auto injection_rate = this->injection_rate;

    // Load the minimum D.B product for plasma injection
    auto DdotB_inj = this->DdotB_inj;

    //--------------------------------------------------------------------------------//
    // Compute the plasma magnetization
    //--------------------------------------------------------------------------------//
    
    // Load target sigma
    auto sigma_inj = this->sigma_inj;

    // Compute the electron density
    m_analysis->particles_GR(m_electrons, this->diagnostics);

    // Call the total sigma array and store the electron density in it for now
    auto sigma_total = this->m_sigma_total;
    Kokkos::deep_copy(sigma_total, m_analysis->m_density);

    // Then compute the ion density
    m_analysis->particles_GR(m_ions, this->diagnostics);
    auto ion_density = m_analysis->m_density;

    // Add the ion density and compute sigma
    zeltron_for("compute_sigma", 0, m_mpi->size_x, 0, m_mpi->size_y, 0, m_mpi->size_z, KOKKOS_LAMBDA(int i, int j, int k) {
        
        // Call the metric elements
        auto m = Metric::get_metric_elements(coordinates, rgp(i), thgp(j), phgp(k), spin); // i, j, k

        // Electron density
        double ne = sigma_total(i,j,k);

        // Ion density
        double ni = ion_density(i,j,k);

        // Compute the total plasma density: electrons + ions
        double total_density = ne + ni;

        // Compute B^2 = h_ij B^i B^j
        double Bsquared = m.hxx * Br(i,j,k)  * Br(i,j,k)  + 2.0 * m.hxz * Br(i,j,k)  * Bph(i,j,k) + 
                          m.hyy * Bth(i,j,k) * Bth(i,j,k) +       m.hzz * Bph(i,j,k) * Bph(i,j,k);

        // Store B^2 into ion density
        ion_density(i,j,k) = Bsquared;

        // Compute sigma_total
        sigma_total(i,j,k) = (total_density != 0.0) ? Bsquared / (4.0 * pi * me * c * c * (ne + mass_ratio * ni) ) : 10. * sigma_inj;

    });

    // Pointer to B^2
    auto Bsquared = ion_density;

    //--------------------------------------------------------------------------------//
    // Inject new electrons
    //--------------------------------------------------------------------------------//
    m_electrons->m_distributions->spatial_uniform(injected_particles, Ninj, n0, PPC, xinj_min, xinj_max, yinj_min, yinj_max, zinj_min, zinj_max, spin);
    m_electrons->m_distributions->maxwell_juttner(injected_particles, Ninj);

    // Convert the particle momenta from coordinate-based to covariant components
    zeltron_for("electrons_covariant", 0, Ninj, KOKKOS_LAMBDA(int i) {
        
        Metric::coordinates_to_covariant(injected_particles(i, 0), injected_particles(i, 1), injected_particles(i, 2), injected_particles(i, 3), injected_particles(i, 4), injected_particles(i, 5), spin, coordinates);

        // Get the cell indices from the particle position
        int ir  =             Spacing::get_cell_index(injected_particles(i, 0), rgp(0) , dr , grid_type_x);
        int ith = (dim > 1) ? Spacing::get_cell_index(injected_particles(i, 1), thgp(0), dth, grid_type_y) : 0;
        int iph = (dim > 2) ? Spacing::get_cell_index(injected_particles(i, 2), phgp(0), dph, grid_type_z) : 0;

        // Compute the cell volume
        double dV = Metric::cell_volume(coordinates, rgp(ir), rgp(ir+1), thgp(ith), thgp(ith+1), phgp(iph), phgp(iph+1), dim, spin);

        // Call the metric elements
        auto m = Metric::get_metric_elements(coordinates, rgp(ir), thgp(ith), phgp(iph), spin); // i, j, k

        // Injection density
        double ninj = n0 * Bsquared(ir,ith,iph) / (B0 * B0);

        // Compute D.B/B^2
        double D_r  = m.hxx * Dr(ir,ith,iph) + m.hxz * Dph(ir,ith,iph);
        double D_th = m.hyy * Dth(ir,ith,iph);
        double D_ph = m.hxz * Dr(ir,ith,iph) + m.hzz * Dph(ir,ith,iph);

        auto DdotB = (D_r * Br(ir,ith,iph) + D_th * Bth(ir,ith,iph) + D_ph * Bph(ir,ith,iph)) / Bsquared(ir,ith,iph);

        // Restrict injection in region where sigma > sigma_inj and D.B/B^2 > DdotB_inj
        injected_particles(i, 6) = ((sigma_total(ir,ith,iph) > sigma_inj) && (std::abs(DdotB) > DdotB_inj)) ? injection_rate * ninj * dV / PPC : 0.0;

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
void Wald::custom_boundariesE(const double it)
{
    
    // Not applicable in this setup

}

//************************************************************************************//

void Wald::custom_boundariesB(const double it)
{
    
    // Not applicable in this setup

}

//************************************************************************************//
// Destructor
//************************************************************************************//
Wald::~Wald()
{

}