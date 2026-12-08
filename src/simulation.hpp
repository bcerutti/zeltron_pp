//************************************************************************************//
// Zeltron++: A particle-in-cell code to explore relativistic plasma astrophysics
// Copyright (C) 2024 Benoit Cerutti (IPAG/CNRS) and contributors (see AUTHORS file)
// Licensed under CeCILL 2.1 License, see LICENSE for more information
//************************************************************************************//

/**
 * @file simulation.hpp
 * @brief Main simulation class for Zeltron++: orchestrates the entire PIC simulation workflow.
 * @note This is the base class with derived classes for PIC (pic.hpp) and GRPIC (grpic.hpp) simulations.
 */

#pragma once

// C++ headers
#include <stdlib.h>
#include <cstdlib>
#include <cstring>
#include <cmath>
#include <fstream>

// Zeltron++ headers
#include "zeltron.hpp"
#include "mpi/mpi.hpp"
#include "grid/grid.hpp"
#include "fields/fields.hpp"
#include "fields/fields_sr.hpp"
#include "fields/fields_gr.hpp"
#include "particles/particles.hpp"
#include "particles/particles_sr.hpp"
#include "particles/particles_gr.hpp"
#include "setups/setup.hpp"
#include "setups/species_config.hpp"
#include "currents/currents.hpp"
#include "outputs/analysis.hpp"
#include "outputs/dump.hpp"
#include "outputs/tracker.hpp"
#include <vector>
#include <string>

class Simulation
{
    public:

    // Constructor
    Simulation(int argc, char* argv[]);

    // Initialize the simulation
    void initialize();

    // Generate the initial setup
    virtual void generate_setup() = 0;

    // Push and deposit all particles
    virtual void update_particles(const int it) = 0;

    // Update the electromagnetic fields
    virtual void update_fields(const int it) = 0;

    // Analyze and dump the data
    virtual void analyze_and_dump(const int it) = 0;

    // Restart the simulation from the latest checkpoint
    virtual void restart() = 0;

    // Checkpoint the simulation
    virtual void checkpoint(const int it) = 0;

    // Finalize the simulation
    void finalize();

    // Destructor
    virtual ~Simulation();

    // Simulation restart time step
    int time_restart = 0;

    protected:

    // Objects
    Mpi *mpi;
    Dump *dump;
    Grid *grid;
    Currents *currents;
    Fields *fields;
    Setup *setup;
    Analysis *analyze;

    // Particle diagnostic structure
    ParticleDiagnostics diagnostics;

    // Particle species (arbitrary number)
    std::vector<Particles*> species;
    std::vector<std::string> species_names;
    std::map<std::string, Particles*> species_map;
    std::vector<Tracker*> trackers;

    // Timer Kokkos
    Kokkos::Timer timer;

    // Compute times
    double time_init = 0.0;
    double tpush     = 0.0;
    double tfields   = 0.0;
    double tdump     = 0.0;
    double tmpi      = 0.0;
    double tcheck    = 0.0;
    double trestart  = 0.0;
    double time_sim  = 0.0;
    double tstep     = 0.0;

};
