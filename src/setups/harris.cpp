//************************************************************************************//
// Zeltron++: A particle-in-cell code to explore relativistic plasma astrophysics
// Copyright (C) 2024 Benoit Cerutti (IPAG/CNRS) and contributors (see AUTHORS file)
// Licensed under CeCILL 2.1 License, see LICENSE for more information
//************************************************************************************//

#include "setups/harris.hpp"

using namespace constants;

//************************************************************************************//
// The constructor
//************************************************************************************//
Harris::Harris(const Grid *mygrid, Mpi *mpi, Fields *myfields, Analysis *myanalysis) : Setup(mygrid, mpi, myfields, myanalysis)
{

    // Load boundary conditions
    BoundaryConditions bc = this->bc;

    // Define default boundary conditions for the harris setup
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

    // Set the drifting particles parameters
    this->beta_drift =  0.6;
    this->gamma_drift = 1.0 / sqrt(1.0 - this->beta_drift * this->beta_drift);
    this->theta_drift = 0.25;

    // Set the guide field component (in units of B0)
    this->guide_field = 0.0;

    // Compute the layer thickness from the Harris equilibrium condition
    this->delta = 2.0 * this->theta_drift * me * c * c / (this->beta_drift * this->gamma_drift * e * this->B0);
    
}

//************************************************************************************//
// Define the particle species
//************************************************************************************//
std::vector<SpeciesConfig> Harris::define_species()
{
    return {
        {"electrons", me                    , -e},
        {"ions"     , me * params.mass_ratio,  e}
    };
}

//************************************************************************************//
// Initialize the fields
//************************************************************************************//
void Harris::set_fields()
{

    // Load the fiducial magnetic field
    auto B0 = this->B0;

    // Load the guide field
    auto guide_field = this->guide_field;

    // Load the layer thickness
    auto delta = this->delta;
    
    // Global boundaries
    double ymin = params.ymin;
    double ymax = params.ymax;

    // Midway
    double yhalf = 0.5 * (ymax + ymin);
    
    // Layer midplanes positions
    double y14   = 0.25 * (ymax - ymin) + ymin;
    double y34   = 0.75 * (ymax - ymin) + ymin;

    // Calling the grid
    auto yyeep = m_grid->yyeep;
    auto ygp   = m_grid->ygp;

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
        // Double periodic Harris sheets configuration
        if (ygp(j) < yhalf) {
        Bx(i,j,k) = -B0 * std::tanh (( yyeep(j) - y14 ) / delta);
        } 
        else {
        Bx(i,j,k) =  B0 * std::tanh (( yyeep(j) - y34 ) / delta);
        }

        By(i,j,k) = 0.0;
        Bz(i,j,k) = guide_field * B0;
    });

}

//************************************************************************************//
// Initialize the particles
//************************************************************************************//
void Harris::set_particles(const std::map<std::string, Particles*> &species)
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
    
    //--------------------------------------------------------------------------------//
    // Step 1: Set the background plasma
    //--------------------------------------------------------------------------------//
    // Spatial distribution: uniform
    m_electrons->m_distributions->spatial_uniform(electrons, m_electrons->m_NP, this->n0, PPC, xinj_min, xinj_max, yinj_min, yinj_max, zinj_min, zinj_max);
    
    // Put ions at the same position as electrons to ensure charge conservation initially
    Kokkos::deep_copy(ions, electrons);
    m_ions->m_NP = m_electrons->m_NP;    

    // Momentum distribution: Maxwell-Juttner
    // First initialize the Maxwell-Juttner distributions
    m_electrons->m_distributions->initialize_maxwell_juttner(this->theta);
    m_ions->m_distributions->initialize_maxwell_juttner(this->theta / params.mass_ratio);

    // Then generate the particle momenta
    m_electrons->m_distributions->maxwell_juttner(electrons, m_electrons->m_NP);
    m_ions->m_distributions->maxwell_juttner(ions, m_ions->m_NP);

    //--------------------------------------------------------------------------------//
    // Step 2: Set the drifting plasma
    //--------------------------------------------------------------------------------//
    // We want to keep a single particle population representing both the background and the drifting plasma.
    // To do so, we will transform half of the particles into drifting particles within +/- 3*delta from each current sheet
    // and boost the weight of the remaining background particles to conserve the total number density.

    // First initialize the drifting Maxwell-Juttner distributions
    m_electrons->m_distributions->initialize_drifting_maxwellian(this->theta_drift, this->beta_drift * this->gamma_drift);
    m_ions->m_distributions->initialize_drifting_maxwellian(this->theta_drift / params.mass_ratio, this->beta_drift * this->gamma_drift);

    // Then generate the drifting particle momenta
    this->double_layer(m_electrons);
    this->double_layer(m_ions);

}

//************************************************************************************//
// Double Harris layer generator
//************************************************************************************//
void Harris::double_layer(Particles *species)
{

    // Get the particle array
    auto particles = species->m_particles;

    // Get the distributions
    auto distributions = species->m_distributions;

    // Define the direction of the drifting particles
    int direction = (species->m_charge) / e;

    // Particle per cell
    int PPC = params.PPC;

    // Load Harris sheet parameters
    auto beta_drift  = this->beta_drift;
    auto gamma_drift = this->gamma_drift;
    auto theta_drift = this->theta_drift;
    auto delta       = this->delta;
    auto ndrift      = this->ndrift;

    // Box size
    double ymin = params.ymin;
    double ymax = params.ymax;

    // Get cell size
    double dx = m_grid->get_dx();
    double dy = m_grid->get_dy();
    double dz = m_grid->get_dz();

    // Midway
    double yhalf = 0.5 * (ymax + ymin);
    
    // Layer midplanes positions
    double y14   = 0.25 * (ymax - ymin) + ymin;
    double y34   = 0.75 * (ymax - ymin) + ymin;

    // Compute the drifting particle number density from the Harris equilibrium condition
    ndrift = ( theta_drift * me * c * c ) / ( 4.0 * pi * e * e * beta_drift * beta_drift * gamma_drift * delta * delta );

    // Initialize the random number pool
    auto rand_pool = generate_random_pool(m_mpi->prank + 123456, params.seed);

    // Call the cumulative distributions
    auto udist_parallel                   = distributions->udist_parallel;
    auto cumulative_distribution_parallel = distributions->cumulative_distribution_parallel;
    auto udist_s                          = distributions->udist_s;
    auto cumulative_distribution_s        = distributions->cumulative_distribution_s;

    // Generating a double Harris layer
    zeltron_for("gen_drifting_maxwell_juttner", 0, species->m_NP, KOKKOS_LAMBDA(int i) {

        // Generate a random number
        auto rand_gen = rand_pool.get_state();

        // Get the particle position
        auto ypart = particles(i, 1);

        // Check if the particle is eligible to be drifting
        bool is_down = (ypart > (y14 - 3.0*delta) && ypart < (y14 + 3.0*delta));
        bool is_up   = (ypart > (y34 - 3.0*delta) && ypart < (y34 + 3.0*delta));

        // Generate the parallel momentum
        double upara = Distributions::sample_distribution1D(rand_gen.drand(), udist_parallel, cumulative_distribution_parallel);
        
        // Generate the auxiliary momentum
        double us = Distributions::sample_distribution2D(rand_gen.drand(), upara, udist_parallel, udist_s, cumulative_distribution_s);

        // Compute the perpendicular momentum
        double uperp = us * Kokkos::sqrt(1.0 + upara * upara);

        // Define isotropic angular distribution
        double phi0 = 2.0 * pi * rand_gen.drand();

        // The particle is located within the lower layer
        if (is_down) {

            if (i % 2 == 0) { // Even particle indices are drifting!
                particles(i, 3) = uperp * std::cos(phi0);
                particles(i, 4) = uperp * std::sin(phi0);
                particles(i, 5) = direction * upara;
                // Weight: Set the Harris solution and boost by a factor 2 due to the odd/even sampling
                particles(i, 6) = ndrift * std::pow(std::cosh((ypart - y14) / delta), -2.0) * (dx * dy * dz / PPC) * 2.0;
            }
            else { // Odd particle indices remains in the background
                // Boost the weight by a factor 2 due to the odd/even sampling
                particles(i, 6) = particles(i, 6) * 2.0;
            }

        }

        // The particle is located within the upper layer
        if (is_up) {

            if (i % 2 == 0) { // Even particle indices are drifting!
                particles(i, 3) = uperp * std::cos(phi0);
                particles(i, 4) = uperp * std::sin(phi0);
                particles(i, 5) = - direction * upara;
                particles(i, 6) = ndrift * std::pow(std::cosh((ypart - y34) / delta), -2.0) * (dx * dy * dz / PPC) * 2.0;
            }
            else { // Odd particle indices remains in the background
                // Boost the weight by a factor 2 due to the odd/even sampling
                particles(i, 6) = particles(i, 6) * 2.0;
            }

        }

        rand_pool.free_state(rand_gen);
            
        });

}

//************************************************************************************//
// Destructor
//************************************************************************************//
Harris::~Harris()
{

}