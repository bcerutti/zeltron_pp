//************************************************************************************//
// Zeltron++: A particle-in-cell code to explore relativistic plasma astrophysics
// Copyright (C) 2024 Benoit Cerutti (IPAG/CNRS) and contributors (see AUTHORS file)
// Licensed under CeCILL 2.1 License, see LICENSE for more information
//************************************************************************************//

/**
 * @file main.cpp
 * @brief Contains the code initialization and the main loop of the simulation.
 */

// Zeltron++ headers
#include "zeltron.hpp"
#include "simulation.hpp"
#include "pic.hpp"
#include "grpic.hpp"

using namespace constants;

int main(int argc, char* argv[]){
    
    // Initialize MPI
    #ifdef WITH_MPI
    MPI_Init(&argc, &argv);
    #endif

    // Initialize Kokkos
    Kokkos::initialize(argc, argv);

    {

        // Create the simulation object
        Simulation *sim = nullptr;

        // Select the simulation type: PIC or GRPIC
        if      (params.simulation == "PIC")   sim = new PIC  (argc, argv);
        else if (params.simulation == "GRPIC") sim = new GRPIC(argc, argv);
        else throw std::runtime_error("Unknown simulation type: " + params.simulation);

        // Initialize the simulation
        sim->initialize();

        // Generate the initial setup
        sim->generate_setup();
        
        // Restart from latest checkpoint if any
        sim->restart();

        // Initial dump
        sim->analyze_and_dump(sim->time_restart);

        // Begin the main loop in time
        for (int it = 1 + sim->time_restart; it < params.NT; it++)
        {

            // Step 1: Push the particles and deposit the currents
            sim->update_particles(it);

            // Step 2: Update the fields
            sim->update_fields(it);

            // Step 3: Dump data to disk
            sim->analyze_and_dump(it);

            // Step 4: Checkpoint
            sim->checkpoint(it);

        }

        // Finalize the simulation
        sim->finalize();
        delete sim;

    }
    
    // Finalize Kokkos
    Kokkos::finalize();

    // Finalize MPI
    #ifdef WITH_MPI
    MPI_Finalize();
    #endif

    return(0);
}
