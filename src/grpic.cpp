//************************************************************************************//
// Zeltron++: A particle-in-cell code to explore relativistic plasma astrophysics
// Copyright (C) 2024 Benoit Cerutti (IPAG/CNRS) and contributors (see AUTHORS file)
// Licensed under CeCILL 2.1 License, see LICENSE for more information
//************************************************************************************//

#include "grpic.hpp"
#include "setups/all_setups.hpp"

using namespace constants;

//************************************************************************************//
// Constructor
//************************************************************************************//
GRPIC::GRPIC(int argc, char* argv[]) : Simulation(argc, argv)
{

}

//************************************************************************************//
// Generate the initial setup
//************************************************************************************//
void GRPIC::generate_setup()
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
    fields = new Fields_gr(grid, mpi, currents);

    // Generate the analysis tools and the particle momenta grid
    analyze = new Analysis(grid, mpi, dump, fields);
    analyze->generate_ugrid();

    // Generate the setup (defines which species are needed)
    if      (params.setup == "bondi") setup = new Bondi(grid, mpi, fields, analyze);
    else if (params.setup == "wald")  setup = new Wald (grid, mpi, fields, analyze);
    else throw std::runtime_error("Unknown setup: " + params.setup);

    // Ask the setup which species it needs, then create all particle species
    auto species_configs = setup->define_species();
    auto species_index = 0;
    for (auto &cfg : species_configs) {
        species.push_back(new Particles_gr(cfg.mass, cfg.charge, fields, currents, grid, mpi, species_index));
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

    // If not restarting the simulation, perform the initial push for the field solver
    if (time_restart == 0)
    {

        // Perform the initial push for the field solver to compute B^0, D^1/2, B^1, D^3/2.
        // Local reference to the fields object for concision
        Fields &f = *fields;

        // Initialize the currents
        currents->reset();

        // Copy B(t=0) into B1
        Kokkos::deep_copy(f.m_Bx1, f.m_Bx);
        Kokkos::deep_copy(f.m_By1, f.m_By);
        Kokkos::deep_copy(f.m_Bz1, f.m_Bz);

        // Compute E and H at t=0
        f.computeE(f.m_Dx, f.m_Dy, f.m_Dz, f.m_Bx, f.m_By, f.m_Bz, setup);
        f.computeH(f.m_Bx, f.m_By, f.m_Bz, f.m_Dx, f.m_Dy, f.m_Dz, setup);

        // Push the fields by one half time step: B^1/2 and D^1/2
        f.GRpushB(f.m_Bx, f.m_By, f.m_Bz, 0.5, 0.5, setup);
        f.GRpushD(f.m_Dx, f.m_Dy, f.m_Dz, currents->m_Jx, currents->m_Jy, currents->m_Jz, 0.5, 0.5, setup);

        // Copy D^1/2 into D1
        Kokkos::deep_copy(f.m_Dx1, f.m_Dx);
        Kokkos::deep_copy(f.m_Dy1, f.m_Dy);
        Kokkos::deep_copy(f.m_Dz1, f.m_Dz);

        // Compute E^1/2 and H^1/2
        f.computeE(f.m_Dx, f.m_Dy, f.m_Dz, f.m_Bx, f.m_By, f.m_Bz, setup);
        f.computeH(f.m_Bx, f.m_By, f.m_Bz, f.m_Dx, f.m_Dy, f.m_Dz, setup);

        // Push the fields by one half time step: B^1 and D^1
        f.GRpushB(f.m_Bx, f.m_By, f.m_Bz, 1.0, 0.5, setup);
        f.GRpushD(f.m_Dx, f.m_Dy, f.m_Dz, currents->m_Jx, currents->m_Jy, currents->m_Jz, 1.0, 0.5, setup);

        // Compute H^1
        f.computeH(f.m_Bx, f.m_By, f.m_Bz, f.m_Dx, f.m_Dy, f.m_Dz, setup);

        // Compute D^3/2
        f.GRpushD(f.m_Dx, f.m_Dy, f.m_Dz, currents->m_Jx, currents->m_Jy, currents->m_Jz, 1.5, 0.5, setup);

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
void GRPIC::update_particles(const int it)
{

    // Time stamp
    Kokkos::fence();
    tstep = timer.seconds();

    // Initialize MPI times
    mpi->reset_timer();

    // Do nothing here: in GRPIC the particle pusher is intertwined with the field solver, so everything is done in update_fields()

}

//************************************************************************************//
// Update the electromagnetic fields
//************************************************************************************//
void GRPIC::update_fields(const int it)
{

    // Time stamp
    Kokkos::fence();
    tfields = timer.seconds();
    double mpi_fields_start = mpi->time_fields;

    // Local reference to the fields object for concision
    Fields &f = *fields;

    // We start with: B^{n-1} (m_B1), D^{n-1/2} (m_D1), B^{n} (m_B), D^{n+1/2} (m_D)
    // x^{n+1/2}, u^{n}, and J^{n} (m_J0) and rho^{n+1/2} (m_rho)

    // Compute B^{n-1/2} (m_B1) and D^{n} (m_D1)
    f.half(f.m_Bx1, f.m_By1, f.m_Bz1, f.m_Bx, f.m_By, f.m_Bz);
    f.half(f.m_Dx1, f.m_Dy1, f.m_Dz1, f.m_Dx, f.m_Dy, f.m_Dz);

    // Compute E^n
    f.computeE(f.m_Dx1, f.m_Dy1, f.m_Dz1, f.m_Bx, f.m_By, f.m_Bz, setup);

    // Push B^{n+1/2}
    f.GRpushB(f.m_Bx1, f.m_By1, f.m_Bz1, it+0.5, 1.0, setup);

    // Compute E^{n+1/2}
    f.computeE(f.m_Dx, f.m_Dy, f.m_Dz, f.m_Bx1, f.m_By1, f.m_Bz1, setup);

    // Save B^{n} into B1 for the next iteration
    Kokkos::deep_copy(f.m_Bx1, f.m_Bx);
    Kokkos::deep_copy(f.m_By1, f.m_By);
    Kokkos::deep_copy(f.m_Bz1, f.m_Bz);

    // Push B^{n+1}
    f.GRpushB(f.m_Bx, f.m_By, f.m_Bz, it+1.0, 1.0, setup);

    // Use the E field to store momentarily B^{n} and then B^{n+1/2} for the particle pusher
    // NB: E is no more used after this point so it is safe to use it as a buffer
    // For clarity, we define a local alias Bp which refers to E in memory
    auto m_Bxp = f.m_Ex;
    auto m_Byp = f.m_Ey;
    auto m_Bzp = f.m_Ez;

    // Copy B^{n} into Bp
    Kokkos::deep_copy(m_Bxp, f.m_Bx1);
    Kokkos::deep_copy(m_Byp, f.m_By1);
    Kokkos::deep_copy(m_Bzp, f.m_Bz1);

    // Compute B^{n+1/2} again for the particle pusher
    f.half(m_Bxp, m_Byp, m_Bzp, f.m_Bx, f.m_By, f.m_Bz);

    // Measure duration of the fields update (part 1)
    Kokkos::fence();
    auto tfields_part1 = timer.seconds() - tfields;
    double mpi_fields_part1 = mpi->time_fields - mpi_fields_start;

    //************************************************************************************//
    // Apply the particle pusher
    //************************************************************************************//

    // Time stamp
    Kokkos::fence();
    tpush = timer.seconds();
    double mpi_fields_push_start = mpi->time_fields;

    if (params.track_particles) {
        // Initialize the trackers at it = time_track
        for (size_t s = 0; s < species.size(); s++) {
            trackers[s]->initialize(species_names[s] + "_tags", it);
        }
    }

    // Initialize the currents
    currents->reset();
    
    // Update the particles' momenta and positions
    // u^n     -> u^n+1
    // x^n+1/2 -> x^n+3/2
    // And deposit the currents
    // rho^n+3/2, J^n+1
    for (auto *sp : species) {
        sp->GRpush_and_deposit(it, f.m_Dx, f.m_Dy, f.m_Dz, m_Bxp, m_Byp, m_Bzp, setup);
    }

    // Apply MPI exchanges and boundary conditions for the currents
    currents->boundary_conditions(setup);

    // Save J^{n+1} into J1
    Kokkos::deep_copy(currents->m_Jx1, currents->m_Jx);
    Kokkos::deep_copy(currents->m_Jy1, currents->m_Jy);
    Kokkos::deep_copy(currents->m_Jz1, currents->m_Jz);

    // Compute J^{n+1/2} = (J^n + J^{n+1}) / 2
    currents->half();

    // Save J^{n+1} into J0 for the next iteration
    Kokkos::deep_copy(currents->m_Jx0, currents->m_Jx1);
    Kokkos::deep_copy(currents->m_Jy0, currents->m_Jy1);
    Kokkos::deep_copy(currents->m_Jz0, currents->m_Jz1);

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
    double mpi_fields_push = mpi->time_fields - mpi_fields_push_start;
    tmpi = mpi->time_particles + mpi->time_currents + mpi_fields_push;
    tpush = timer.seconds() - tpush - tmpi;

    //************************************************************************************//
    // End particle pusher and back to the field solver
    //************************************************************************************//

    // Time stamp
    Kokkos::fence();
    tfields = timer.seconds();
    double mpi_fields_part2_start = mpi->time_fields;

    // Compute H^{n+1/2}
    f.computeH(m_Bxp, m_Byp, m_Bzp, f.m_Dx, f.m_Dy, f.m_Dz, setup);

    // Push D^{n+1}
    f.GRpushD(f.m_Dx1, f.m_Dy1, f.m_Dz1, currents->m_Jx, currents->m_Jy, currents->m_Jz, it+1.0, 1.0, setup);

    // Compute H^{n+1}
    f.computeH(f.m_Bx, f.m_By, f.m_Bz, f.m_Dx1, f.m_Dy1, f.m_Dz1, setup);

    // Save D^{n+1/2} into m_D1 for the next iteration
    Kokkos::deep_copy(f.m_Dx1, f.m_Dx);
    Kokkos::deep_copy(f.m_Dy1, f.m_Dy);
    Kokkos::deep_copy(f.m_Dz1, f.m_Dz);

    // Push D^{n+3/2}
    f.GRpushD(f.m_Dx, f.m_Dy, f.m_Dz, currents->m_Jx1, currents->m_Jy1, currents->m_Jz1, it+1.5, 1.0, setup);
    
    // Measure duration of the full fields update
    Kokkos::fence();
    double mpi_fields_part2 = mpi->time_fields - mpi_fields_part2_start;
    double mpi_fields = mpi_fields_part1 + mpi_fields_part2;
    tfields = tfields_part1 + timer.seconds() - tfields - mpi_fields;

    // Adding the MPI fields communication time to the full MPI timer
    tmpi += mpi_fields;

    // We end the iteration with: B^{n} (m_B1), D^{n+1/2} (m_D1), B^{n+1} (m_B), D^{n+3/2} (m_D)
    // x^{n+3/2}, u^{n+1}, and J^{n+1} (m_J0) and rho^{n+3/2} (m_rho)

}

//************************************************************************************//
// Analyze and dump the data
//************************************************************************************//
void GRPIC::analyze_and_dump(const int it)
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
        dump->field(fields->m_Dx, "fields/Dx", it);
        dump->field(fields->m_Dy, "fields/Dy", it);
        dump->field(fields->m_Dz, "fields/Dz", it);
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
        analyze->particles_GR(species[s], diagnostics, species_names[s], it, true);
    }

    // Dump the particles to disk
    if (params.dump_particles) {
        for (size_t s = 0; s < species.size(); s++) {
            dump->particles(species[s]->m_particles, species[s]->m_NP, "particles/" + species_names[s], it);
        }
    }

    // Analyze and dump the divergence of the fields
    if (params.dump_divergences) {
        fields->divergence();
        dump->field(fields->divD, "divergences/divD", it);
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
void GRPIC::restart()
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
    // B^i t^{n-1} and D^i t^{n-1/2}
    dump->restore_field(fields->m_Bx1, "fields/Bxm", time_restart);
    dump->restore_field(fields->m_By1, "fields/Bym", time_restart);
    dump->restore_field(fields->m_Bz1, "fields/Bzm", time_restart);
    dump->restore_field(fields->m_Dx1, "fields/Dxm", time_restart);
    dump->restore_field(fields->m_Dy1, "fields/Dym", time_restart);
    dump->restore_field(fields->m_Dz1, "fields/Dzm", time_restart);
    // B^i t^{n} and D^i t^{n+1/2}
    dump->restore_field(fields->m_Bx, "fields/Bx", time_restart);
    dump->restore_field(fields->m_By, "fields/By", time_restart);
    dump->restore_field(fields->m_Bz, "fields/Bz", time_restart);
    dump->restore_field(fields->m_Dx, "fields/Dx", time_restart);
    dump->restore_field(fields->m_Dy, "fields/Dy", time_restart);
    dump->restore_field(fields->m_Dz, "fields/Dz", time_restart);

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
void GRPIC::checkpoint(const int it)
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
        // B^i t^{n-1} and D^i t^{n-1/2}
        dump->field(fields->m_Bx1, "fields/Bxm", it, true);
        dump->field(fields->m_By1, "fields/Bym", it, true);
        dump->field(fields->m_Bz1, "fields/Bzm", it, true);
        dump->field(fields->m_Dx1, "fields/Dxm", it, true);
        dump->field(fields->m_Dy1, "fields/Dym", it, true);
        dump->field(fields->m_Dz1, "fields/Dzm", it, true);
        // B^i t^{n} and D^i t^{n+1/2}
        dump->field(fields->m_Bx, "fields/Bx", it, true);
        dump->field(fields->m_By, "fields/By", it, true);
        dump->field(fields->m_Bz, "fields/Bz", it, true);
        dump->field(fields->m_Dx, "fields/Dx", it, true);
        dump->field(fields->m_Dy, "fields/Dy", it, true);
        dump->field(fields->m_Dz, "fields/Dz", it, true);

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
GRPIC::~GRPIC()
{

}