//************************************************************************************//
// Zeltron++: A particle-in-cell code to explore relativistic plasma astrophysics
// Copyright (C) 2024 Benoit Cerutti (IPAG/CNRS) and contributors (see AUTHORS file)
// Licensed under CeCILL 2.1 License, see LICENSE for more information
//************************************************************************************//

/**
 * @file grpic.hpp
 * @brief General Relativistic PIC simulation class for Zeltron++: derived from the base Simulation class.
 */

#pragma once

#include "simulation.hpp"

class GRPIC : public Simulation
{

    public:

    // Constructor
    GRPIC(int argc, char* argv[]);

    // Generate the initial setup
    void generate_setup() override;

    // Push and deposit all particles
    void update_particles(const int it) override;

    // Update the electromagnetic fields
    void update_fields(const int it) override;

    // Analyze and dump the data
    void analyze_and_dump(const int it) override;

    // Restart the simulation from the latest checkpoint
    void restart() override;

    // Checkpoint the simulation
    void checkpoint(const int it) override;

    // Destructor
    ~GRPIC();

    private:

};