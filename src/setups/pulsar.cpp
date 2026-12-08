//************************************************************************************//
// Zeltron++: A particle-in-cell code to explore relativistic plasma astrophysics
// Copyright (C) 2024 Benoit Cerutti (IPAG/CNRS) and contributors (see AUTHORS file)
// Licensed under CeCILL 2.1 License, see LICENSE for more information
//************************************************************************************//

#include "setups/pulsar.hpp"

using namespace constants;

//************************************************************************************//
// The constructor
//************************************************************************************//
Pulsar::Pulsar(const Grid *mygrid, Mpi *mpi, Fields *myfields, Analysis *myanalysis) : Setup(mygrid, mpi, myfields, myanalysis)
{

    // Load boundary conditions
    BoundaryConditions bc = this->bc;

    // Define default boundary conditions for the Pulsar setup
    // Fields
    if (bc.fields_xmin == 0) this->bc.fields_xmin = 2; // Reflective
    if (bc.fields_xmax == 0) this->bc.fields_xmax = 4; // Absorbing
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
    
    // Set the injected particle density at the surface of the star in terms of the fiducial Goldreich-Julian density
    this->ninj = 2.0 * this->nGJ;

    // Set the injected number of particles per cell
    this->PPC_inj = params.PPC;

    // Allocate the injected particle array
    int Ninj_max = (mpi->NCXp * mpi->NCYp * mpi->NCZp) * this->PPC_inj;
    this->m_injected_particles = ZeltronParticleArray<double>("injected_particles", Ninj_max, 8);

}

//************************************************************************************//
// Define the particle species
//************************************************************************************//
std::vector<SpeciesConfig> Pulsar::define_species()
{
    return {
        {"electrons", me                    , -e},
        {"ions"     , me * params.mass_ratio,  e}
    };
}

//************************************************************************************//
// Initialize the fields
//************************************************************************************//
void Pulsar::set_fields()
{

    // Calling the grid
    auto rgp   = m_grid->xgp; // r
    auto thgp  = m_grid->ygp; // theta
    auto phgp  = m_grid->zgp; // phi
    auto ryeep  = m_grid->xyeep;
    auto thyeep = m_grid->yyeep;
    auto phyeep = m_grid->zyeep;

    // Calling the fields
    auto Er  = m_fields->m_Ex;
    auto Eth = m_fields->m_Ey;
    auto Eph = m_fields->m_Ez;
    auto Br  = m_fields->m_Bx;
    auto Bth = m_fields->m_By;
    auto Bph = m_fields->m_Bz;

    // Calling the surface magnetic field
    double B0 = this->B0;

    // Calling the star radius
    double rstar = params.xmin;

    // Magnetic moment of the star
    double mu = B0 * rstar * rstar * rstar;

    // Obliquity angle
    double chi = params.obliquity;

    // Initialiazing the fields
    zeltron_for("initialize_Allfields", 0, m_mpi->size_x, 0, m_mpi->size_y, 0, m_mpi->size_z, KOKKOS_LAMBDA(int i, int j, int k) {
        // Efield
        Er(i,j,k)  = 0.0;
        Eth(i,j,k) = 0.0;
        Eph(i,j,k) = 0.0;

        // Bfield
        Br (i,j,k) = get_Br (rgp  (i), thyeep(j), phyeep(k), mu, chi, 0.0);
        Bth(i,j,k) = get_Bth(ryeep(i), thgp  (j), phyeep(k), mu, chi, 0.0);
        Bph(i,j,k) = get_Bph(ryeep(i), thyeep(j), phgp  (k), mu, chi, 0.0);

    });

}

//************************************************************************************//
// Initialize the particles
//************************************************************************************//
void Pulsar::set_particles(const std::map<std::string, Particles*> &species)
{

    // Initialize with an empty magnetosphere
    auto *m_electrons = species.at("electrons");
    auto *m_ions      = species.at("ions");
    m_electrons->m_NP = 0;
    m_ions->m_NP = 0;
    
}

//************************************************************************************//
// Inject particles
//************************************************************************************//
void Pulsar::inject_particles(const double it, const std::map<std::string, Particles*> &species)
{

    // Calling the particles
    auto *m_electrons = species.at("electrons");
    auto *m_ions      = species.at("ions");
    auto electrons    = m_electrons->m_particles;
    auto ions         = m_ions->m_particles;

    // Get grid types
    auto grid_type_r = Spacing::get_grid_type(params.grid_x);

    // Load light-cylinder radius
    double Rlc = params.Rlc;

    // Load the kick speed
    double u0 = params.u0;

    // Will contain the injected particle arrays
    auto injected_particles = this->m_injected_particles;

    // Initialize the number of injected particles
    int Ninj = 0;

    // Define the injection boundaries
    double xinj_min = params.xmin;
    double xinj_max = Spacing::position(params.xmin, 1.0, m_grid->get_dx(), grid_type_r); // First cell from the star surface
    double yinj_min = params.ymin;
    double yinj_max = params.ymax;
    double zinj_min = params.zmin;
    double zinj_max = params.zmax;

    // First clean particles within the injection layer
    m_electrons->m_distributions->clean_injection(electrons, m_electrons->m_NP, xinj_min, xinj_max, yinj_min, yinj_max, zinj_min, zinj_max);
    m_ions->m_distributions->clean_injection(ions, m_ions->m_NP, xinj_min, xinj_max, yinj_min, yinj_max, zinj_min, zinj_max);

    // Inject new electrons
    m_electrons->m_distributions->spatial_uniform(injected_particles, Ninj, this->ninj, this->PPC_inj, xinj_min, xinj_max, yinj_min, yinj_max, zinj_min, zinj_max);

    // Set the particle momenta to the E×B drift velocity at the surface of the star
    zeltron_for("gen_cold_beam", 0, Ninj, KOKKOS_LAMBDA(int i) {

        double r  = injected_particles(i,0);
        double th = injected_particles(i,1);

        // R/Rlc = r * sin(theta) / Rlc
        double Rcyl = r * sin(th) / Rlc;

        // Gamma = sqrt(1 + (R/Rlc)^2)
        double Gamma_M = Kokkos::sqrt(1.0 + Rcyl * Rcyl);

        injected_particles(i, 3) = u0;
        injected_particles(i, 4) = 0.0;
        injected_particles(i, 5) = 0.0;

    });

    m_electrons->add_injected_particles(injected_particles, Ninj);

    // Add the same particles as new ions
    m_ions->add_injected_particles(injected_particles, Ninj);

}

//************************************************************************************//
// Customized boundary conditions for the EM fields
//************************************************************************************//
void Pulsar::custom_boundariesE(const double it)
{
    
    // Calling the grid
    auto rgp    = m_grid->xgp;   // r
    auto thyeep = m_grid->yyeep; // theta
    auto phgp   = m_grid->zgp;   // phi

    // Calling the E-field
    auto Eth = m_fields->m_Ey; // Eth
    auto Eph = m_fields->m_Ez; // Eph

    // Calling the surface magnetic field
    double B0 = this->B0;

    // Calling the star radius
    double rstar = params.xmin;

    // Magnetic moment of the star
    double mu = B0 * rstar * rstar * rstar;

    // Calling the light-cylinder radius
    double Rlc = params.Rlc;

    // Obliquity angle
    double chi = params.obliquity;

    // Simulation time step
    auto dt = m_grid->get_dt();

    // Check if the MPI domain touches the star surface
    bool is_rmin = ( m_grid->xgp_host(1) == rstar );

    // Enforce co-rotation at the surface of the star
    zeltron_for("enforce_corotation", 0, m_mpi->size_y, 0, m_mpi->size_z, KOKKOS_LAMBDA(int j, int k) {

        // Compute Br
        double Omega_t  = c * it * dt / Rlc;
        double Br_temp  = get_Br(rgp(1), thyeep(j), phgp(k), mu, chi, Omega_t);
        
        // Only Eth and Eph sit on the surface and need to be enforced, Er must be left free
        Eth(1,j,k)  = - (rgp  (1) / Rlc) * sin(thyeep(j)) * Br_temp  * is_rmin + Eth(1,j,k) * !is_rmin;
        Eph(1,j,k)  =   0.0 * is_rmin                                          + Eph(1,j,k) * !is_rmin;

    });

}

//************************************************************************************//

void Pulsar::custom_boundariesB(const double it)
{
    
    // Calling the grid
    auto rgp   = m_grid->xgp;    // r
    auto thyeep = m_grid->yyeep; // theta
    auto phyeep = m_grid->zyeep; // phi

    // Calling the B-field
    auto Br  = m_fields->m_Bx; // Br

    // Calling the surface magnetic field
    double B0 = this->B0;

    // Calling the star radius
    double rstar = params.xmin;

    // Magnetic moment of the star
    double mu = B0 * rstar * rstar * rstar;

    // Calling the light-cylinder radius
    double Rlc = params.Rlc;

    // Obliquity angle
    double chi = params.obliquity;

    // Simulation time step
    auto dt = m_grid->get_dt();

    // Check if the MPI domain touches the star surface
    bool is_rmin = ( m_grid->xgp_host(1) == rstar );

    // Enforce the surface magnetic field at the star surface
    zeltron_for("initialize_Allfields", 0, m_mpi->size_y, 0, m_mpi->size_z, KOKKOS_LAMBDA(int j, int k) {

        // Omega * t
        double Omega_t = c * it * dt / Rlc;

        // Only Br sits on the surface and needs to be enforced, Bth and Bph must be left free
        Br(1,j,k) = get_Br(rgp(1), thyeep(j), phyeep(k), mu, chi, Omega_t) * is_rmin + Br(1,j,k) * !is_rmin;

    });

}

//************************************************************************************//
// Destructor
//************************************************************************************//
Pulsar::~Pulsar()
{

}