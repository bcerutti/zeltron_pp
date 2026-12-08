//************************************************************************************//
// Zeltron++: A particle-in-cell code to explore relativistic plasma astrophysics
// Copyright (C) 2024 Benoit Cerutti (IPAG/CNRS) and contributors (see AUTHORS file)
// Licensed under CeCILL 2.1 License, see LICENSE for more information
//************************************************************************************//

#include "setups/shear.hpp"

using namespace constants;

//************************************************************************************//
// The constructor
//************************************************************************************//
Shear::Shear(const Grid *mygrid, Mpi *mpi, Fields *myfields, Analysis *myanalysis) : Setup(mygrid, mpi, myfields, myanalysis)
{

    // Load boundary conditions
    BoundaryConditions bc = this->bc;

    // Define default boundary conditions for the shear setup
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
    
    // Set the initial shear boundary layer thickness (where counter-streaming flows overlap)
    this->delta = 0.0125 * (params.ymax - params.ymin);

}

//************************************************************************************//
// Define the particle species
//************************************************************************************//
std::vector<SpeciesConfig> Shear::define_species()
{
    return {
        {"electrons", me                    , -e},
        {"ions"     , me * params.mass_ratio,  e}
    };
}

//************************************************************************************//
// Initialize the fields
//************************************************************************************//
void Shear::set_fields()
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

    // Calling the fiducial magnetic field
    auto B0 = this->B0;
    
    // Initialiazing the fields
    zeltron_for("initialize_Allfields", 0, m_mpi->size_x, 0, m_mpi->size_y, 0, m_mpi->size_z, KOKKOS_LAMBDA(int i, int j, int k) {
        // Efield
        Ex(i,j,k) = 0.0;
        Ey(i,j,k) = 0.0;
        Ez(i,j,k) = 0.0;

        // Bfield
        Bx(i,j,k) = B0;
        By(i,j,k) = 0.0;
        Bz(i,j,k) = 0.0;
    });

}

//************************************************************************************//
// Initialize the particles
//************************************************************************************//
void Shear::set_particles(const std::map<std::string, Particles*> &species)
{

    // Load plasma speed at injection
    double u0 = params.u0;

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
    // First initialize the drifting Maxwell-Juttner distribution
    m_electrons->m_distributions->initialize_drifting_maxwellian(this->theta, u0);
    m_ions->m_distributions->initialize_drifting_maxwellian(this->theta / params.mass_ratio, u0);

    // Then generate the particle momenta
    this->double_shear(m_electrons);
    this->double_shear(m_ions);

}

//************************************************************************************//
// Double-shear layer generator
//************************************************************************************//
void Shear::double_shear(Particles *species)
{

    // Get the particle array
    auto particles = species->m_particles;

    // Get the distributions
    auto distributions = species->m_distributions;

    // Transverse box size
    auto ymax = params.ymax;
    auto ymin = params.ymin;

    // Location of the shear layers
    double ydown = 0.25 * (ymax - ymin) + ymin;
    double yup   = 0.75 * (ymax - ymin) + ymin;

    // Load initial shear layer thickness
    auto delta = this->delta;

    // Initialize a random number pool
    auto rand_pool = generate_random_pool(m_mpi->prank + 123456 + species->m_species_index * 1000, params.seed);

    // Call the cumulative distributions
    auto udist_parallel                   = distributions->udist_parallel;
    auto cumulative_distribution_parallel = distributions->cumulative_distribution_parallel;
    auto udist_s                          = distributions->udist_s;
    auto cumulative_distribution_s        = distributions->cumulative_distribution_s;

    // Generating a double shear layer
    zeltron_for("gen_drifting_maxwell_juttner", 0, species->m_NP, KOKKOS_LAMBDA(int i) {

        // Generate a random number
        auto rand_gen = rand_pool.get_state();

        // Generate the parallel momentum
        double upara = Distributions::sample_distribution1D(rand_gen.drand(), udist_parallel, cumulative_distribution_parallel);
        
        // Generate the auxiliary momentum
        double us = Distributions::sample_distribution2D(rand_gen.drand(), upara, udist_parallel, udist_s, cumulative_distribution_s);

        // Compute the perpendicular momentum
        double uperp = us * Kokkos::sqrt(1.0 + upara * upara);

        // Define isotropic angular distribution
        double phi0 = 2.0 * pi * rand_gen.drand();

        double ypart = particles(i, 1);

        // Pull a random number for the drifting direction in the shear boundary layers
        double ran_layer = rand_gen.drand();

        // Momenta 
        // Drift along +/-x
        if ( ypart > (ydown - delta) && ypart < (yup + delta) ) {
            particles(i, 3) =  upara;
            particles(i, 4) =  uperp * std::cos(phi0);
            particles(i, 5) =  uperp * std::sin(phi0);

            // Shear layers: counter-streaming flows
            if ( ypart < (ydown + delta) || ypart > (yup - delta) ) {
                if (ran_layer < 0.5) {
                    particles(i, 3) = -upara;
                }
            }

        }
        else {
            particles(i, 3) = -upara;
            particles(i, 4) =  uperp * std::cos(phi0);
            particles(i, 5) =  uperp * std::sin(phi0);
        }

        rand_pool.free_state(rand_gen);
            
        });

}

//************************************************************************************//
// Destructor
//************************************************************************************//
Shear::~Shear()
{

}