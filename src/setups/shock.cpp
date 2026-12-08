//************************************************************************************//
// Zeltron++: A particle-in-cell code to explore relativistic plasma astrophysics
// Copyright (C) 2024 Benoit Cerutti (IPAG/CNRS) and contributors (see AUTHORS file)
// Licensed under CeCILL 2.1 License, see LICENSE for more information
//************************************************************************************//

#include "setups/shock.hpp"

using namespace constants;

//************************************************************************************//
// The constructor
//************************************************************************************//
Shock::Shock(const Grid *mygrid, Mpi *mpi, Fields *myfields, Analysis *myanalysis) : Setup(mygrid, mpi, myfields, myanalysis)
{

    // Load boundary conditions
    BoundaryConditions bc = this->bc;

    // Define default boundary conditions for the shock setup
    // Fields
    if (bc.fields_xmin == 0) this->bc.fields_xmin = 2; // Reflective
    if (bc.fields_xmax == 0) this->bc.fields_xmax = 3; // Zero-gradient
    if (bc.fields_ymin == 0) this->bc.fields_ymin = 1; // Periodic
    if (bc.fields_ymax == 0) this->bc.fields_ymax = 1; // Periodic
    if (bc.fields_zmin == 0) this->bc.fields_zmin = 1; // Periodic
    if (bc.fields_zmax == 0) this->bc.fields_zmax = 1; // Periodic
    // Particles
    if (bc.particles_xmin == 0) this->bc.particles_xmin = 2; // Reflective
    if (bc.particles_xmax == 0) this->bc.particles_xmax = 3; // Absorbing
    if (bc.particles_ymin == 0) this->bc.particles_ymin = 1; // Periodic
    if (bc.particles_ymax == 0) this->bc.particles_ymax = 1; // Periodic
    if (bc.particles_zmin == 0) this->bc.particles_zmin = 1; // Periodic
    if (bc.particles_zmax == 0) this->bc.particles_zmax = 1; // Periodic
    
    // Compute the bulk flow 3-velocity normalized to c
    this->v0 = std::sqrt(1.0 - 1.0 / (1.0 + params.u0 * params.u0));

    // Compute the lab frame density: nlab = n0 * Gamma0 = n0 * sqrt(1+u0^2)
    this->nlab = this->n0 * std::sqrt(1.0 + params.u0 * params.u0);

    // Compute the lab frame magnetic field: Blab = B0 * Gamma0 = B0 * sqrt(1+u0^2)
    this->Blab = this->B0 * std::sqrt(1.0 + params.u0 * params.u0);

    // Set the initial position of the injector
    this->xinj0 = 0.05 * params.xmax;

    // Set the lab-frame temperature of the beam
    this->theta_beam = 0.001;

    // Set the injected number of particles per cell
    this->PPC_inj = params.PPC;

    // Allocate the injected particle array
    int Ninj_max = (mpi->NCXp * mpi->NCYp * mpi->NCZp) * this->PPC_inj;
    this->m_injected_particles = ZeltronParticleArray<double>("injected_particles", Ninj_max, 8);

}

//************************************************************************************//
// Define the particle species
//************************************************************************************//
std::vector<SpeciesConfig> Shock::define_species()
{
    return {
        {"electrons", me                    , -e},
        {"ions"     , me * params.mass_ratio,  e}
    };
}

//************************************************************************************//
// Initialize the fields
//************************************************************************************//
void Shock::set_fields()
{

    // Calling the grid
    auto xgp   = m_grid->xgp;
    auto ygp   = m_grid->ygp;
    auto zgp   = m_grid->zgp;
    auto xyeep = m_grid->xyeep;
    auto yyeep = m_grid->yyeep;
    auto zyeep = m_grid->zyeep;

    // Calling the fields
    auto Ex = m_fields->m_Ex;
    auto Ey = m_fields->m_Ey;
    auto Ez = m_fields->m_Ez;
    auto Bx = m_fields->m_Bx;
    auto By = m_fields->m_By;
    auto Bz = m_fields->m_Bz;

    // Calling the lab frame magnetic field
    double Blab = this->Blab;

    // Calling v0
    double v0 = this->v0;

    // Initialiazing the fields
    zeltron_for("initialize_Allfields", 0, m_mpi->size_x, 0, m_mpi->size_y, 0, m_mpi->size_z, KOKKOS_LAMBDA(int i, int j, int k) {
        // Efield
        Ex(i,j,k) = 0.0;
        Ey(i,j,k) = -v0 * Blab;
        Ez(i,j,k) = 0.0;

        // Bfield
        Bx(i,j,k) = 0.0;
        By(i,j,k) = 0.0;
        Bz(i,j,k) = Blab;
    });

}

//************************************************************************************//
// Initialize the particles
//************************************************************************************//
void Shock::set_particles(const std::map<std::string, Particles*> &species)
{

    // Load plasma speed at injection
    double u0 = params.u0;
    
    // Load PPC
    int PPC  = params.PPC;

    // Define the INITIAL injection boundaries
    double xinj_min = params.xmin;
    double xinj_max = this->xinj0;
    double yinj_min = params.ymin;
    double yinj_max = params.ymax;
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
    m_electrons->m_distributions->spatial_uniform(electrons, m_electrons->m_NP, this->nlab, PPC, xinj_min, xinj_max, yinj_min, yinj_max, zinj_min, zinj_max);

    // Put ions at the same position as electrons to ensure charge neutrality initially
    Kokkos::deep_copy(ions, electrons);
    m_ions->m_NP = m_electrons->m_NP;

    // Then generate the particle momenta: Driting Maxwellian
    m_electrons->m_distributions->initialize_drifting_maxwellian(theta_beam, -u0); // Initialize
    m_ions->m_distributions->initialize_drifting_maxwellian(theta_beam / params.mass_ratio, -u0); // Initialize
    m_electrons->m_distributions->drifting_maxwell_juttner(electrons, m_electrons->m_NP, 0);
    m_ions->m_distributions->drifting_maxwell_juttner(ions, m_ions->m_NP, 0);

}

//************************************************************************************//
// Inject particles
//************************************************************************************//
void Shock::inject_particles(const double it, const std::map<std::string, Particles*> &species)
{
    
    // Calling the particles
    auto *m_electrons = species.at("electrons");
    auto *m_ions      = species.at("ions");
    auto electrons    = m_electrons->m_particles;
    auto ions         = m_ions->m_particles;

    // Will contain the injected particle arrays
    auto injected_particles = this->m_injected_particles;

    // Initialize the number of injected particles
    int Ninj = 0;

    // Define the injection boundaries
    double xinj_min = this->xinj0 + (it - 1 - this->v0) * c * m_grid->get_dt();
    double xinj_max = this->xinj0 +  it                 * c * m_grid->get_dt();
    double yinj_min = params.ymin;
    double yinj_max = params.ymax;
    double zinj_min = params.zmin;
    double zinj_max = params.zmax;

    // Stop the injector once it reaches the outer boundary
    if (xinj_max > params.xmax) {
        xinj_max = params.xmax;
        xinj_min = params.xmax - (this->v0 * c * m_grid->get_dt());
    } 

    // Inject new electrons
    m_electrons->m_distributions->spatial_uniform(injected_particles, Ninj, this->nlab, this->PPC_inj, xinj_min, xinj_max, yinj_min, yinj_max, zinj_min, zinj_max);
    m_electrons->m_distributions->drifting_maxwell_juttner(injected_particles, Ninj, 0);
    m_electrons->add_injected_particles(injected_particles, Ninj);

    // Reuse the injected electrons array as new ions
    // Change the momentum distribution only
    m_ions->m_distributions->drifting_maxwell_juttner(injected_particles, Ninj, 0);
    m_ions->add_injected_particles(injected_particles, Ninj);

}

//************************************************************************************//
// Customized boundary conditions for the EM fields
//************************************************************************************//
void Shock::custom_boundariesE(const double it)
{
    
    // Calling the grid
    auto xgp = m_grid->xgp;

    // Calling the E-field
    auto Ex = m_fields->m_Ex;
    auto Ey = m_fields->m_Ey;
    auto Ez = m_fields->m_Ez;

    // Calling the lab frame magnetic field
    double Blab = this->Blab;

    // Calling v0
    double v0 = this->v0;

    // position of the injector
    double xinj = this->xinj0 + it * c * m_grid->get_dt();

    // Enforce to initial values upstream of the injector
    zeltron_for("enforce_upstream_Efield", 0, m_mpi->size_x, 0, m_mpi->size_y, 0, m_mpi->size_z, KOKKOS_LAMBDA(int i, int j, int k) {
        if (xgp(i) >= xinj) {
            Ex(i,j,k) = 0.0;
            Ey(i,j,k) = -v0 * Blab;
            Ez(i,j,k) = 0.0;
        }
    });

}

//************************************************************************************//

void Shock::custom_boundariesB(const double it)
{
    
    // Calling the grid
    auto xgp   = m_grid->xgp;

    // Calling the B-field
    auto Bx = m_fields->m_Bx;
    auto By = m_fields->m_By;
    auto Bz = m_fields->m_Bz;

    // Calling the lab frame magnetic field
    double Blab = this->Blab;

    // position of the injector
    double xinj = this->xinj0 + it * c * m_grid->get_dt();

    // Enforce to initial values upstream of the injector
    zeltron_for("enforce_upstream_Bfield", 0, m_mpi->size_x, 0, m_mpi->size_y, 0, m_mpi->size_z, KOKKOS_LAMBDA(int i, int j, int k) {
        if (xgp(i) >= xinj) {
            Bx(i,j,k) = 0.0;
            By(i,j,k) = 0.0;
            Bz(i,j,k) = Blab;
        }
    });

}

//************************************************************************************//
// Destructor
//************************************************************************************//
Shock::~Shock()
{

}