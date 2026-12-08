//************************************************************************************//
// Zeltron++: A particle-in-cell code to explore relativistic plasma astrophysics
// Copyright (C) 2024 Benoit Cerutti (IPAG/CNRS) and contributors (see AUTHORS file)
// Licensed under CeCILL 2.1 License, see LICENSE for more information
//************************************************************************************//

/**
 * @file shear.hpp
 * @brief This derived class implements a classical double-shear layer to study the relativistic Kelvin-Helmholtz instability.
 */

#pragma once

#include "setups/setup.hpp"

class Shear : public Setup
{

    public:

    // Constructor
    Shear(const Grid *mygrid, Mpi *mpi, Fields *myfields, Analysis *myanalysis);

    // Declare the particle species
    std::vector<SpeciesConfig> define_species() override;

    // Initialize the fields
    void set_fields() override;

    // Initialize the particles
    void set_particles(const std::map<std::string, Particles*> &species) override;
    
    // Generate a double-shear layer
    void double_shear(Particles *species);

    // Destructor
    ~Shear();
    
    // Initial shear boundary layer half-thickness (where counter-streaming flows overlap)
    double delta;

    private:

};
