//************************************************************************************//
// Zeltron++: A particle-in-cell code to explore relativistic plasma astrophysics
// Copyright (C) 2024 Benoit Cerutti (IPAG/CNRS) and contributors (see AUTHORS file)
// Licensed under CeCILL 2.1 License, see LICENSE for more information
//************************************************************************************//

#include "particles/particles.hpp"
#include "mpi/mpi.hpp"

using namespace constants;

//************************************************************************************//
// The constructor
//************************************************************************************//
Particles::Particles(const double mass, const double charge, const Fields *myfields, Currents *mycurrents, const Grid *mygrid, Mpi *mpi, int species_index) :
                     m_fields(myfields) , m_currents(mycurrents), m_grid(mygrid), m_mpi(mpi)
{

    // Initialize the particle attributes
    this->m_mass   = mass;
    this->m_charge = charge;

    // Initialize the particle species index
    this->m_species_index = species_index;

    // Load the number of grid cells per MPI process
    auto NCXp = m_mpi->NCXp;
    auto NCYp = m_mpi->NCYp;
    auto NCZp = m_mpi->NCZp;

    // Initialize the total number of particles per MPI process
    this->m_NP = NCXp*NCYp*NCZp*params.PPC;

    // Initilize the total number of particles per MPI process with an extra safety factor
    // This is to avoid dynamic allocation during the simulation
    this->m_NP_safe = static_cast<int>((1.0 + m_mpi->safety_factor) * this->m_NP);
    
    // Allocate the particles on the device
    // The particle array is defined as a 2D array with 8 columns:
    // x, y, z, ux, uy, uz, weight, tag
    this->m_particles = ZeltronParticleArray<double>("particles", m_NP_safe, 8);

    // Allocate the particles buffer on the device (for sorting and MPI communication)
    this->m_particles_buffer = ZeltronParticleArray<double>("particles_buffer", m_NP_safe, 8);

    #ifdef WITH_MPI
    // Allocate the particle counter leaving the domain towards each MPI neighbor
    this->Nparticle_out = ZeltronArray1D<int>("Nparticle_out", 26);
    #endif

    // Create and initialize the Distributions object for particle initialization and momentum distribution
    this->m_distributions = new Distributions(m_grid, m_mpi, species_index);
    
    //--------------------------------------------------------------------------------//
    //--------------------- FOR PARTICLE SORTING AND CLEANING ------------------------//
    //--------------------------------------------------------------------------------//

    // Allocate the particles counter per cell on the device
    this->m_particles_counter = ZeltronArray3D<int>("particles_counter", NCXp+2, NCYp+2, NCZp+2);

    // Allocate the prefix sum for particle sorting on the device
    this->m_particles_prefix_sum = ZeltronArray3D<int>("particles_prefix_sum", NCXp+2, NCYp+2, NCZp+2);

    // Allocate the counter of particles still active (with non-zero weights)
    this->count_active_particles = ZeltronArray1D<int>("count_active_particles", 1);

    // Time interval
    this->m_dt = m_grid->get_dt();

    //--------------------------------------------------------------------------------//
    //----------------------------- FOR PARTICLE TRACKER -----------------------------//
    //--------------------------------------------------------------------------------//

    if (params.track_particles) {

        // Load number of tracked particles
        int Ntracked = params.Nparticles_tracked;

        // Load the dump frequency
        int dump_frequency = params.dump_frequency;

        // Set the number of particle properties to store
        // Properties: [x, y, z, ux, uy, uz, wght, tag, Ex, Ey, Ez, Bx, By, Bz] add more here if needed
        this->Ntracked_data = 14;

        // Allocate the tracked tags
        this->tracked_tags = ZeltronArray1D<uint64_t>("tracked_tags", Ntracked);

        // Allocate the LOCAL tracked particle data
        this->tracked_data = ZeltronArray2D<double>("tracked_data", Ntracked, Ntracked_data);

        // Allocate the GLOBAL tracked particle data
        if (mpi->prank == 0) {
            // Process 0 will manage the global tracked data...
            this->tracked_data_time = ZeltronArray3D<double>("tracked_data_time", Ntracked, Ntracked_data, dump_frequency);
        } else {
            // ...thus no need to allocate it on other processes
            this->tracked_data_time = ZeltronArray3D<double>("tracked_data_time", 0, 0, 0);
        }

    }

    //--------------------------------------------------------------------------------//

}

//************************************************************************************//
// Update the particle momentum and deposit the currents (in PIC only)
//************************************************************************************//
void Particles::push_and_deposit(const int it, Setup *setup)
{
    // This function is implemented in the derived classes particles_pic.cpp
}

//************************************************************************************//
// Update the particle momentum and deposit the currents (in GRPIC only)
//************************************************************************************//
void Particles::GRpush_and_deposit(const int it, ZeltronArray3D<double> &Dx, ZeltronArray3D<double> &Dy, ZeltronArray3D<double> &Dz,
                                                 ZeltronArray3D<double> &Bx, ZeltronArray3D<double> &By, ZeltronArray3D<double> &Bz, Setup *setup)
{
    // This function is implemented in the derived classes particles_grpic.cpp
}

//************************************************************************************//
// Particle sorting: Match the particle layout in memory with their position in the grid
//************************************************************************************//
void Particles::sort()
{

    // Copy the parameters on the device
    auto dparams = params;

    // Simulation dimension
    auto dim = m_mpi->dim;

    // Load the number of grid cells per MPI process
    auto NCXp = m_mpi->NCXp;
    auto NCYp = m_mpi->NCYp;
    auto NCZp = m_mpi->NCZp;

    // Calling the grid
    auto xgp = m_grid->xgp;
    auto ygp = m_grid->ygp;
    auto zgp = m_grid->zgp;

    // Load the number of particles per MPI process
    int m_NP = this->m_NP;

    // Calling the particles and arrays
    auto m_particles            = this->m_particles;
    auto m_particles_buffer     = this->m_particles_buffer;
    auto m_particles_counter    = this->m_particles_counter;
    auto m_particles_prefix_sum = this->m_particles_prefix_sum;

    // Get cell size
    double dx = m_grid->get_dx();
    double dy = m_grid->get_dy();
    double dz = m_grid->get_dz();

    // Get grid types
    auto grid_x = Spacing::get_grid_type(dparams.grid_x);
    auto grid_y = Spacing::get_grid_type(dparams.grid_y);
    auto grid_z = Spacing::get_grid_type(dparams.grid_z);

    // Initialize the particles counter and prefix sum
    Kokkos::deep_copy(m_particles_counter, 0);
    Kokkos::deep_copy(m_particles_prefix_sum, 0);

    // Count the number of particles per cell
    zeltron_for("count_particles", 0, m_NP, KOKKOS_LAMBDA(int i) {

        // Get the cell indices from the particle position
        int ix =             Spacing::get_cell_index(m_particles(i, 0), xgp(0), dx, grid_x);
        int iy = (dim > 1) ? Spacing::get_cell_index(m_particles(i, 1), ygp(0), dy, grid_y) : 0;
        int iz = (dim > 2) ? Spacing::get_cell_index(m_particles(i, 2), zgp(0), dz, grid_z) : 0;

        // Increment the counter
        Kokkos::atomic_add(&m_particles_counter(ix, iy, iz), 1);

    });

    // Prefix sum (cummulative sum) of the particles counter
    // NB: Must fold the 3D loop into a 1D loop for parallel_scan
    Kokkos::parallel_scan("cummulative_sum", NCXp * NCYp * NCZp, KOKKOS_LAMBDA(int i, int &cumulate, const bool final) {

        // Unfold the loop on the 3D grid
        int ix =  i % NCXp + 1;
        int iy = (dim > 1) ? ((i / NCXp) % NCYp + 1) : 0;
        int iz = (dim > 2) ? (i / (NCXp * NCYp) + 1) : 0;

        cumulate += m_particles_counter(ix, iy, iz);

        if (final) {
            m_particles_prefix_sum(ix, iy, iz) = cumulate;
        }

    });

    // Sort the particles based on their cell index
    zeltron_for("sort_particles", 0, m_NP, KOKKOS_LAMBDA(int i) {

        // Get the cell indices from the particle position
        int ix =             Spacing::get_cell_index(m_particles(i, 0), xgp(0), dx, grid_x);
        int iy = (dim > 1) ? Spacing::get_cell_index(m_particles(i, 1), ygp(0), dy, grid_y) : 0;
        int iz = (dim > 2) ? Spacing::get_cell_index(m_particles(i, 2), zgp(0), dz, grid_z) : 0;
        
        // Get the particle index
        int inew = Kokkos::atomic_fetch_add(&m_particles_prefix_sum(ix, iy, iz), -1) - 1;

        // Copy the particle to the buffer
        for (int j = 0; j < 8; j++) {
            m_particles_buffer(inew, j) = m_particles(i, j);
        }

    });

    // Copy the sorted particles back to the original array
    zeltron_for("copy_sorted_particles", 0, m_NP, KOKKOS_LAMBDA(int i) 
    {
        for (int j = 0; j < 8; j++) {
            m_particles(i, j) = m_particles_buffer(i, j);
        }
    });

}

//************************************************************************************//
// Add new injected particles to the particle array
//************************************************************************************//
void Particles::add_injected_particles(const ZeltronParticleArray<double> &injected_particles, const int Ninj)
{   

    // Load the particle array to which we will add new particles
    auto particles = this->m_particles;

    // Load the number of active particles (before injection)
    int m_NP = this->m_NP;

    // Check the particle size and resize if necessary
    if (m_NP + Ninj > particles.extent(0))
    { 

        // Resize the particle array with an extra safety factor
        int new_size = static_cast<int>((1.0 + m_mpi->safety_factor) * (m_NP + Ninj));
        Kokkos::resize(this->m_particles, new_size, 8);
        particles = this->m_particles;

        // Resize the particle buffer as well
        Kokkos::resize(this->m_particles_buffer, new_size, 8);

    }

    // Add the injected particle array to the particle array
    zeltron_for("update_particles", 0, Ninj, KOKKOS_LAMBDA(int i) 
    {
        for (int j = 0; j < 8; j++) {
            particles(i + m_NP, j) = injected_particles(i, j);
        }
    });

    // Update the new number of active particles
    this->m_NP = m_NP + Ninj;
    
}

//************************************************************************************//
// Compute the total number of particles for a given species (all MPI processes)
//************************************************************************************//
uint64_t Particles::total_number_particles() const
{

    // Convert the number of particles per MPI process to uint64_t
    uint64_t NP_local = static_cast<uint64_t>(this->m_NP);

    // Declare and initialize the total number of particles (all MPI processes)
    uint64_t NP_total = 0;

    #ifdef WITH_MPI
    MPI_Allreduce(&NP_local, &NP_total, 1, MPI_UINT64_T, MPI_SUM, MPI_COMM_WORLD);
    #else
    NP_total = NP_local;
    #endif

    return NP_total;

}

//************************************************************************************//
// Destructor
//************************************************************************************//
Particles::~Particles()
{
    
    // Delete the Distributions object
    delete m_distributions;

}
