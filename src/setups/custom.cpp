//************************************************************************************//
// Zeltron++: A particle-in-cell code to explore relativistic plasma astrophysics
// Copyright (C) 2024 Benoit Cerutti (IPAG/CNRS) and contributors (see AUTHORS file)
// Licensed under CeCILL 2.1 License, see LICENSE for more information
//************************************************************************************//

#include "setups/custom.hpp"

using namespace constants;

//************************************************************************************//
// The constructor
//************************************************************************************//
Custom::Custom(const Grid *mygrid, Mpi *mpi, Fields *myfields, Analysis *myanalysis) : Setup(mygrid, mpi, myfields, myanalysis)
{

    // Load boundary conditions
    BoundaryConditions bc = this->bc;

    // Define the default boundary conditions here
    // Fields
    if (bc.fields_xmin == 0) this->bc.fields_xmin = 1; // Periodic
    if (bc.fields_xmax == 0) this->bc.fields_xmax = 1; // Periodic
    if (bc.fields_ymin == 0) this->bc.fields_ymin = 1; // Periodic
    if (bc.fields_ymax == 0) this->bc.fields_ymax = 1; // Periodic
    if (bc.fields_zmin == 0) this->bc.fields_zmin = 1; // Periodic
    if (bc.fields_zmax == 0) this->bc.fields_zmax = 1; // Periodic
    // Particles
    if (bc.particles_xmin == 0) this->bc.particles_xmin = 1; // Periodic
    if (bc.particles_xmax == 0) this->bc.particles_xmax = 1; // Periodic
    if (bc.particles_ymin == 0) this->bc.particles_ymin = 1; // Periodic
    if (bc.particles_ymax == 0) this->bc.particles_ymax = 1; // Periodic
    if (bc.particles_zmin == 0) this->bc.particles_zmin = 1; // Periodic
    if (bc.particles_zmax == 0) this->bc.particles_zmax = 1; // Periodic

}

//************************************************************************************//
// Define the particle species
//************************************************************************************//
std::vector<SpeciesConfig> Custom::define_species()
{
    return {
        {"electrons", me                    , -e},
        {"ions"     , me * params.mass_ratio,  e}
    };
}

//************************************************************************************//
// Initialize the fields
//************************************************************************************//
void Custom::set_fields()
{
    // Load the needed parameters here...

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

    // Initialiazing the fields
    zeltron_for("initialize_Allfields", 0, m_mpi->size_x, 0, m_mpi->size_y, 0, m_mpi->size_z, KOKKOS_LAMBDA(int i, int j, int k) {
        // Efield
        Ex(i,j,k) = 0.0;
        Ey(i,j,k) = 0.0;
        Ez(i,j,k) = 0.0;

        // Bfield
        Bx(i,j,k) = 0.0;
        By(i,j,k) = 0.0;
        Bz(i,j,k) = 0.0;
    });

}

//************************************************************************************//
// Initialize the particles
//************************************************************************************//
void Custom::set_particles(const std::map<std::string, Particles*> &species)
{
    
    // Load PPC
    int PPC  = params.PPC;

    // Define the injection boundaries
    double xinj_min = params.xmin;
    double xinj_max = params.xmax;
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
    m_electrons->m_distributions->spatial_uniform(electrons, m_electrons->m_NP, this->n0, PPC, xinj_min, xinj_max, yinj_min, yinj_max, zinj_min, zinj_max);
    
    // Put ions at the same position as electrons to ensure charge neutrality initially
    Kokkos::deep_copy(ions, electrons);
    m_ions->m_NP = m_electrons->m_NP;

    // Momentum distribution: Maxwell-Juttner
    // First initialize the Maxwell-Juttner distributions
    m_electrons->m_distributions->initialize_maxwell_juttner(this->theta);
    m_ions->m_distributions->initialize_maxwell_juttner(this->theta / params.mass_ratio);

    // Then generate the particle momenta
    m_electrons->m_distributions->maxwell_juttner(electrons, m_electrons->m_NP);
    m_ions->m_distributions->maxwell_juttner(ions, m_ions->m_NP);

}

//************************************************************************************//
// Destructor
//************************************************************************************//
Custom::~Custom()
{

}