//************************************************************************************//
// Zeltron++: A particle-in-cell code to explore relativistic plasma astrophysics
// Copyright (C) 2024 Benoit Cerutti (IPAG/CNRS) and contributors (see AUTHORS file)
// Licensed under CeCILL 2.1 License, see LICENSE for more information
//************************************************************************************//

/**
 * @file weibel.hpp
 * @brief This derived class implements a classical counter-streaming setup to study the Weibel instability.
 */

#pragma once

#include "setups/setup.hpp"

class Weibel : public Setup
{

    public:

    // Constructor
    Weibel(const Grid *mygrid, Mpi *mpi, Fields *myfields, Analysis *myanalysis);

    // Declare the particle species
    std::vector<SpeciesConfig> define_species() override;

    // Initialize the fields
    void set_fields() override;

    // Initialize the particles
    void set_particles(const std::map<std::string, Particles*> &species) override;

    // Destructor
    ~Weibel();
    
    private:

};
