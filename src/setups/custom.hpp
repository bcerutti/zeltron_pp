//************************************************************************************//
// Zeltron++: A particle-in-cell code to explore relativistic plasma astrophysics
// Copyright (C) 2024 Benoit Cerutti (IPAG/CNRS) and contributors (see AUTHORS file)
// Licensed under CeCILL 2.1 License, see LICENSE for more information
//************************************************************************************//

/**
 * @file custom.hpp
 * @brief Class derived from the Setup class to implement a custom setup.
 * @note This is meant to be a template for users to implement their own setups.
 */

#pragma once

#include "setups/setup.hpp"

class Custom : public Setup
{

    public:

    // Constructor
    Custom(const Grid *mygrid, Mpi *mpi, Fields *myfields, Analysis *myanalysis);

    // Declare the particle species
    std::vector<SpeciesConfig> define_species() override;

    // Initialize the fields
    void set_fields() override;

    // Initialize the particles
    void set_particles(const std::map<std::string, Particles*> &species) override;

    // Destructor
    ~Custom();

    private:

};
