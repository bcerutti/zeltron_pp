//************************************************************************************//
// Zeltron++: A particle-in-cell code to explore relativistic plasma astrophysics
// Copyright (C) 2024 Benoit Cerutti (IPAG/CNRS) and contributors (see AUTHORS file)
// Licensed under CeCILL 2.1 License, see LICENSE for more information
//************************************************************************************//

#include "setups/jet.hpp"

using namespace constants;

//************************************************************************************//
// The constructor
//************************************************************************************//
Jet::Jet(const Grid *mygrid, Mpi *mpi, Fields *myfields, Analysis *myanalysis) : Setup(mygrid, mpi, myfields, myanalysis)
{

    // Load boundary conditions
    BoundaryConditions bc = this->bc;

    // Define default boundary conditions for the Jet setup
    // Fields
    if (bc.fields_xmin == 0) this->bc.fields_xmin = 2; // Reflective
    if (bc.fields_xmax == 0) this->bc.fields_xmax = 4; // Absorbing
    if (bc.fields_ymin == 0) this->bc.fields_ymin = 5; // Axis
    if (bc.fields_ymax == 0) this->bc.fields_ymax = 2; // Reflective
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

    // Set the rotating disk radius
    this->Rdisk = 0.5 * params.ymax;

    // Set the injected number of particles per cell
    this->PPC_inj = params.PPC;

    // Allocate the injected particle array
    int Ninj_max = (mpi->NCXp * mpi->NCYp * mpi->NCZp) * this->PPC_inj;
    this->m_injected_particles = ZeltronParticleArray<double>("injected_particles", Ninj_max, 8);

}

//************************************************************************************//
// Define the particle species
//************************************************************************************//
std::vector<SpeciesConfig> Jet::define_species()
{
    return {
        {"electrons", me                    , -e},
        {"ions"     , me * params.mass_ratio,  e}
    };
}

//************************************************************************************//
// Initialize the fields
//************************************************************************************//
void Jet::set_fields()
{

    // Calling the grid
    auto Zgp    = m_grid->xgp; // Z
    auto Rgp    = m_grid->ygp; // R
    auto phgp   = m_grid->zgp; // phi
    auto Zyeep  = m_grid->xyeep;
    auto Ryeep  = m_grid->yyeep;
    auto phyeep = m_grid->zyeep;

    // Calling the fields
    auto EZ  = m_fields->m_Ex;
    auto ER  = m_fields->m_Ey;
    auto Eph = m_fields->m_Ez;
    auto BZ  = m_fields->m_Bx;
    auto BR  = m_fields->m_By;
    auto Bph = m_fields->m_Bz;

    // Calling the surface magnetic field
    double B0 = this->B0;

    // Initialiazing the fields
    zeltron_for("initialize_Allfields", 0, m_mpi->size_x, 0, m_mpi->size_y, 0, m_mpi->size_z, KOKKOS_LAMBDA(int i, int j, int k) {
        // Efield
        EZ(i,j,k)  = 0.0;
        ER(i,j,k)  = 0.0;
        Eph(i,j,k) = 0.0;

        // Bfield
        BZ(i,j,k)  = B0;
        BR(i,j,k)  = 0.0;
        Bph(i,j,k) = 0.0;
    });

}

//************************************************************************************//
// Initialize the particles
//************************************************************************************//
void Jet::set_particles(const std::map<std::string, Particles*> &species)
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
void Jet::inject_particles(const double it, const std::map<std::string, Particles*> &species)
{

    // Calling the particles
    auto *m_electrons = species.at("electrons");
    auto *m_ions      = species.at("ions");
    auto electrons    = m_electrons->m_particles;
    auto ions         = m_ions->m_particles;

    // Get grid types
    auto grid_type_z = Spacing::get_grid_type(params.grid_x);

    // Load light-cylinder radius
    double Rlc = params.Rlc;

    // Load the kick speed
    double u0 = params.u0;

    // Will contain the injected particle arrays
    auto injected_particles = this->m_injected_particles;

    // Initialize the number of injected particles
    int Ninj = 0;

    // Define the injection boundaries
    double Zinj_min  = params.xmin;
    double Zinj_max  = Spacing::position(params.xmin, 1.0, m_grid->get_dx(), grid_type_z); // First cell from the disk surface
    double Rinj_min  = params.ymin;
    double Rinj_max  = this->Rdisk;
    double phinj_min = params.zmin;
    double phinj_max = params.zmax;

    // First clean particles within the injection layer
    m_electrons->m_distributions->clean_injection(electrons, m_electrons->m_NP, Zinj_min, Zinj_max, Rinj_min, Rinj_max, phinj_min, phinj_max);
    m_ions->m_distributions->clean_injection(ions, m_ions->m_NP, Zinj_min, Zinj_max, Rinj_min, Rinj_max, phinj_min, phinj_max);
    
    // Inject new electrons
    m_electrons->m_distributions->spatial_uniform(injected_particles, Ninj, this->ninj, this->PPC_inj, Zinj_min, Zinj_max, Rinj_min, Rinj_max, phinj_min, phinj_max);

    // Set the particle momenta to the E×B drift velocity at the surface of the disk
    zeltron_for("gen_cold_beam", 0, Ninj, KOKKOS_LAMBDA(int i) {

        // Particle radius
        double R = injected_particles(i,1) / Rlc;

        // Gamma = sqrt(1 + (R/Rlc)^2)
        double Gamma_M = Kokkos::sqrt(1.0 + R * R);

        injected_particles(i, 3) = Gamma_M * R * R / (1.0 + R * R) + u0; // UZ
        injected_particles(i, 4) = 0.0; // UR
        injected_particles(i, 5) = - Gamma_M * R / (1.0 + R * R); // Uphi

    });

    m_electrons->add_injected_particles(injected_particles, Ninj);

    // Add the same particles as new ions
    m_ions->add_injected_particles(injected_particles, Ninj);

}

//************************************************************************************//
// Customized boundary conditions for the EM fields
//************************************************************************************//
void Jet::custom_boundariesE(const double it)
{
    
    // Calling the grid
    auto Ryeep = m_grid->yyeep;

    // Calling the E-field
    auto ER  = m_fields->m_Ey;
    auto Eph = m_fields->m_Ez;

    // Calling the surface magnetic field
    double B0 = this->B0;

    // Calling the light cylinder radius
    double Rlc = params.Rlc;

    // Calling the disk radius
    double Rdisk = this->Rdisk;

    // Check if the MPI domain touches the disk surface
    bool is_zmin = ( m_grid->xgp_host(1) == params.xmin );

    // Enforce co-rotation at the surface of the disk
    zeltron_for("enforce_corotation", 0, m_mpi->size_y, 0, m_mpi->size_z, KOKKOS_LAMBDA(int j, int k) {
        if (Ryeep(j) <= Rdisk){
            ER(1,j,k)  = - B0 * Ryeep(j) / Rlc * is_zmin + ER(1,j,k)  * !is_zmin;
            Eph(1,j,k) =                   0.0 * is_zmin + Eph(1,j,k) * !is_zmin;
        } else {
            ER(1,j,k)  = 0.0 * is_zmin + ER(1,j,k)  * !is_zmin;
            Eph(1,j,k) = 0.0 * is_zmin + Eph(1,j,k) * !is_zmin;
        }
    });

}

//************************************************************************************//

void Jet::custom_boundariesB(const double it)
{

    // Calling the B-field
    auto BZ  = m_fields->m_Bx;

    // Calling the surface magnetic field
    double B0 = this->B0;

    // Calling the disk surface
    double zmin = params.xmin;

    // Check if the MPI domain touches the disk surface
    bool is_zmin = ( m_grid->xgp_host(1) == zmin );

    // Enforce the surface magnetic field at the disk surface
    zeltron_for("initialize_Allfields", 0, m_mpi->size_y, 0, m_mpi->size_z, KOKKOS_LAMBDA(int j, int k) {
        BZ(1,j,k)  = B0 * is_zmin + BZ(1,j,k) * !is_zmin;
    });

}

//************************************************************************************//
// Destructor
//************************************************************************************//
Jet::~Jet()
{

}