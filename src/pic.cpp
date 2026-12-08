//************************************************************************************//
// Zeltron++: A particle-in-cell code to explore relativistic plasma astrophysics
// Copyright (C) 2024 Benoit Cerutti (IPAG/CNRS) and contributors (see AUTHORS file)
// Licensed under CeCILL 2.1 License, see LICENSE for more information
//************************************************************************************//

#include "pic.hpp"
#include "setups/all_setups.hpp"

using namespace constants;

//************************************************************************************//
// Constructor
//************************************************************************************//
PIC::PIC(int argc, char* argv[]) : Simulation(argc, argv)
{

}

//************************************************************************************//
// Generate the initial setup
//************************************************************************************//
void PIC::generate_setup()
{

    // Measure initial walltime
    Kokkos::fence();
    time_init = timer.seconds();
    time_sim  = time_init;

    if (mpi->prank == 0)
    {
        std::cout << "Initialization in progress..." << std::endl;
    }
    
    // Dumps and checkpoints
    dump = new Dump(mpi);

    // Generate the mesh
    grid = new Grid(mpi, dump);
    grid->generate();
    
    // The current densities
    currents = new Currents(grid, mpi);

    // The EM fields
    fields = new Fields_sr(grid, mpi, currents);

    // Generate the analysis tools and the particle momenta grid
    analyze = new Analysis(grid, mpi, dump, fields);
    analyze->generate_ugrid();

    // Generate the setup (defines which species are needed)
    if      (params.setup == "weibel") setup = new Weibel(grid, mpi, fields, analyze);
    else if (params.setup == "harris") setup = new Harris(grid, mpi, fields, analyze);
    else if (params.setup == "jet")    setup = new Jet   (grid, mpi, fields, analyze);
    else if (params.setup == "michel") setup = new Michel(grid, mpi, fields, analyze);
    else if (params.setup == "pulsar") setup = new Pulsar(grid, mpi, fields, analyze);
    else if (params.setup == "custom") setup = new Custom(grid, mpi, fields, analyze);
    else if (params.setup == "shear")  setup = new Shear (grid, mpi, fields, analyze);
    else if (params.setup == "shock")  setup = new Shock (grid, mpi, fields, analyze);
    else throw std::runtime_error("Unknown setup: " + params.setup);

    // Ask the setup which species it needs, then create all particle species
    auto species_configs = setup->define_species();
    auto species_index = 0;
    for (auto &cfg : species_configs) {
        species.push_back(new Particles_sr(cfg.mass, cfg.charge, fields, currents, grid, mpi, species_index));
        species_names.push_back(cfg.name);
        species_index++;
    }

    // Store all species into a map
    for (size_t s = 0; s < species.size(); s++) {
        species_map[species_names[s]] = species[s];
    }

    // Find last checkpoint time if any
    time_restart = dump->find_restart_time();

    // Compute the initial fields
    setup->set_fields();

    // Initialize the particles
    setup->set_particles(species_map);

    // Sort all particles in memory
    for (auto *sp : species) {
        sp->sort();
    }

    if (params.track_particles) {
        // Generate the particle trackers for each species
        for (size_t s = 0; s < species.size(); s++) {
            trackers.push_back(new Tracker(mpi, species[s]));
        }
    }

    // Time stamp
    Kokkos::fence();
    time_sim = timer.seconds() - time_init;

    if (mpi->prank == 0)
    {
        std::cout << "Initialization completed! " << std::endl;
        std::cout << "Initialization time: " << time_sim << " seconds " << std::endl;
    }

}

//************************************************************************************//
// Push particles and deposit currents
//************************************************************************************//
void PIC::update_particles(const int it)
{

    // Time stamp
    Kokkos::fence();
    tstep = timer.seconds();
    tpush = timer.seconds();

    // Initialize MPI times
    mpi->reset_timer();

    if (params.track_particles) {
        // Initialize the trackers at it = time_track
        for (size_t s = 0; s < species.size(); s++) {
            trackers[s]->initialize(species_names[s] + "_tags", it);
        }
    }

    // Initialize the currents
    currents->reset();
    
    // Update the particles' momenta and positions
    // u^n-1/2 -> u^n+1/2
    // x^n -> x^n+1
    // And deposit the currents
    // rho^n+1, J^n+1/2
    for (auto *sp : species) {
        sp->push_and_deposit(it, setup);
    }

    // Apply MPI exchanges and boundary conditions for the currents
    currents->boundary_conditions(setup);

    // Apply digital filtering to the currents (if applicable)
    currents->filter_currents(setup);

    // Exchange particles with the MPI neighbors
    #ifdef WITH_MPI
    for (auto *sp : species) {
        mpi->particles(sp, grid);
    }

    #endif

    // Inject new particles (if applicable)
    setup->inject_particles(it, species_map);

    // Sorting the particle arrays
    if ((it % params.sort_frequency) == 0)
    {
        for (auto *sp : species) {
            sp->sort();
        }
    }

    // Measure duration of the push & deposit step
    Kokkos::fence();
    tmpi = mpi->time_particles + mpi->time_currents + mpi->time_fields;
    tpush = timer.seconds() - tpush - tmpi;

}
//************************************************************************************//
// Update the electromagnetic fields
//************************************************************************************//
void PIC::update_fields(const int it)
{

    // Time stamp
    Kokkos::fence();
    tfields = timer.seconds();
    double mpi_fields_start = mpi->time_fields;

    // Update B^n -> B^n+1/2
    fields->pushB(it + 0.5, 0.5, setup);

    // Update E^n -> E^n+1
    fields->pushE(it + 1.0, 1.0, setup);

    // Update B^n+1/2 -> B^n+1
    fields->pushB(it + 1.0, 0.5, setup);

    // Measure duration of the fields update
    Kokkos::fence();
    double mpi_fields_phase = mpi->time_fields - mpi_fields_start;
    tfields = timer.seconds() - tfields - mpi_fields_phase;

    // Adding the duration of the fields MPI communications to full MPI timer
    tmpi += mpi_fields_phase;

}

//************************************************************************************//
// Analyze and dump the data
//************************************************************************************//
void PIC::analyze_and_dump(const int it)
{

    if ((it % params.dump_frequency) == 0)
    {

    // Time stamp
    Kokkos::fence();
    tdump = timer.seconds();
    
    if (mpi->prank == 0)
    {
        std::cout << "----------------------------------------------------" << std::endl;
        std::cout << "Analysing and dumping data to disk ... " << std::endl;
    }
    
    // Writing data to disk by the host
    if (params.dump_fields) {
        dump->field(fields->m_Ex, "fields/Ex", it);
        dump->field(fields->m_Ey, "fields/Ey", it);
        dump->field(fields->m_Ez, "fields/Ez", it);
        dump->field(fields->m_Bx, "fields/Bx", it);
        dump->field(fields->m_By, "fields/By", it);
        dump->field(fields->m_Bz, "fields/Bz", it);
        // Flux function (for 2D simulations only)
        if (mpi->dim == 2) {
            fields->magnetic_flux_function();
            dump->field(fields->flux_function, "fields/flux_function", it);
        }
    }

    if (params.dump_currents) {
        // sqrt(h)*J^i
        dump->field(currents->m_Jx,  "currents/Jx", it);
        dump->field(currents->m_Jy,  "currents/Jy", it);
        dump->field(currents->m_Jz,  "currents/Jz", it);
    }

    // Analyze and dump the particle distribution function
    for (size_t s = 0; s < species.size(); s++) {
        analyze->particles(species[s], diagnostics, species_names[s], it, true);
    }

    // Dump the particles to disk
    if (params.dump_particles) {
        for (size_t s = 0; s < species.size(); s++) {
            dump->particles(species[s]->m_particles, species[s]->m_NP, "particles/" + species_names[s], it);
        }
    }
    
    // Compute and dump the divergence of the fields
    if (params.dump_divergences) {
        fields->divergence();
        dump->field(fields->divE, "divergences/divE", it);
        dump->field(fields->divB, "divergences/divB", it);
        dump->field(currents->m_rho, "currents/rho", it); // sqrt(h)*rho
    }

    // Dump the tracked particle data
    if (params.track_particles) {
        for (size_t s = 0; s < species.size(); s++) {
            trackers[s]->dump(species[s]->tracked_data_time, "tracked_" + species_names[s], it);
        }
    }

    // Measure duration of the dump step
    Kokkos::fence();
    tdump = timer.seconds() - tdump;

    if (mpi->prank == 0)
    {
        std::cout << "Dumping completed! " << std::endl;
        std::cout << "Dumping time: " << tdump << " seconds " << std::endl;
        std::cout << "----------------------------------------------------" << std::endl;
    }

    // Overview of the computing times for each step and performances
    double total_time = tpush + tfields + tmpi;

    // Compute code performance: compute time per time step per particle per device
    // First compute the total number of particles in the simulation
    uint64_t Nparticles_total = 0;
    for (auto *sp : species) {
        Nparticles_total += sp->total_number_particles();
    }

    #ifdef WITH_MPI
    double performance = total_time / (static_cast<double>(Nparticles_total) / (params.NPX * params.NPY * params.NPZ));
    #else
    double performance = total_time / (static_cast<double>(Nparticles_total));
    #endif

    if (mpi->prank == 0 && it > time_restart)
    {
        std::cout << "Push & deposition            : " << 100. * tpush   / total_time << " % " << std::endl;
        std::cout << "Fields                       : " << 100. * tfields / total_time << " % " << std::endl;
        std::cout << "MPI                          : " << 100. * tmpi    / total_time << " % " << std::endl;
        std::cout << "Time/dt/particle/MPI-process : " << performance << " seconds " << std::endl;
        std::cout << "Total number of particles    : " << Nparticles_total << std::endl;
        std::cout << "----------------------------------------------------" << std::endl;
    }

    }
    
    // Measure duration of the full timestep
    Kokkos::fence();
    tstep = timer.seconds() - tstep;
    time_sim += tstep;

    // Dump computing times
    dump->timeseries({tstep, tpush, tfields, tmpi}, "timing", it);

    // Compute and dump the total energies (EM and kinetic)
    analyze->EM_energy(it);
    for (size_t s = 0; s < species.size(); s++) {
        analyze->kinetic_energy(species[s], species_names[s], it);
    }

    // Display the time step and the computing times
    if ((it % 10) == 0 && mpi->prank == 0 && it > time_restart)
    {
        std::cout << "Time step: " << it << " / " << params.NT << std::endl;
        std::cout << "Computing time per dt: " << tstep << " seconds " << std::endl;
    }

}

//************************************************************************************//
// Restart the simulation from the latest checkpoint
//************************************************************************************//
void PIC::restart()
{

    if (time_restart > 0) {
    // Restart the simulation

    // Time stamp
    Kokkos::fence();
    trestart = timer.seconds();

    if (mpi->prank == 0)
    {
        std::cout << "----------------------------------------------------" << std::endl;
        std::cout << "Restarting the simulation from time step: " << time_restart << std::endl;
    }
            
    // Restore the fields from disk
    dump->restore_field(fields->m_Ex, "fields/Ex", time_restart);
    dump->restore_field(fields->m_Ey, "fields/Ey", time_restart);
    dump->restore_field(fields->m_Ez, "fields/Ez", time_restart);
    dump->restore_field(fields->m_Bx, "fields/Bx", time_restart);
    dump->restore_field(fields->m_By, "fields/By", time_restart);
    dump->restore_field(fields->m_Bz, "fields/Bz", time_restart);

    // Restore the particles from disk
    for (size_t s = 0; s < species.size(); s++) {
        dump->restore_particles(species[s]->m_particles, species[s]->m_NP, "particles/" + species_names[s], time_restart);
        // Resize the particle buffer to match the number of particles
        Kokkos::resize(species[s]->m_particles_buffer, species[s]->m_particles.extent(0), 8);
    }

    if (params.track_particles) {
        // Read particle tags from file to resume particle tracking
        for (size_t s = 0; s < species.size(); s++) {
            trackers[s]->restore(species_names[s] + "_tags");
        }
    }

    // Measure duration of the restart step
    Kokkos::fence();
    trestart = timer.seconds() - trestart;

    if (mpi->prank == 0)
    {
        std::cout << "Restart completed! " << std::endl;
        std::cout << "Restart time: " << trestart << " seconds " << std::endl;
        std::cout << "----------------------------------------------------" << std::endl;
    }

    }

}

//************************************************************************************//
// Checkpoint the simulation
//************************************************************************************//
void PIC::checkpoint(const int it)
{

    #ifdef WITH_MPI
    // Broadcast the simulation time of process 0 to all other processes to guarantee synchronization
    MPI_Bcast(&time_sim, 1, MPI_DOUBLE, 0, MPI_COMM_WORLD);
    #endif

    if (time_sim > params.checkpoint_frequency)
    {

        // Time stamp
        Kokkos::fence();
        tcheck = timer.seconds();

        if (mpi->prank == 0)
        {
            std::cout << "----------------------------------------------------" << std::endl;
            std::cout << "Checkpointing ... " << std::endl;
        }

        // Checkpointing the fields
        dump->field(fields->m_Ex, "fields/Ex", it, true);
        dump->field(fields->m_Ey, "fields/Ey", it, true);
        dump->field(fields->m_Ez, "fields/Ez", it, true);
        dump->field(fields->m_Bx, "fields/Bx", it, true);
        dump->field(fields->m_By, "fields/By", it, true);
        dump->field(fields->m_Bz, "fields/Bz", it, true);

        // Checkpointing the particles
        for (size_t s = 0; s < species.size(); s++) {
            dump->particles(species[s]->m_particles, species[s]->m_NP, "particles/" + species_names[s], it, true);
        }

        // Measure duration of the checkpointing step
        Kokkos::fence();
        tcheck = timer.seconds() - tcheck;

        if (mpi->prank == 0)
        {
            std::cout << "Checkpointing completed! " << std::endl;
            std::cout << "Checkpointing time: " << tcheck << " seconds " << std::endl;
            std::cout << "----------------------------------------------------" << std::endl;
        }

        time_sim = 0.0; // Reset the simulation time after checkpointing

    }

}

//************************************************************************************//
// Destructor
//************************************************************************************//
PIC::~PIC()
{

}