//************************************************************************************//
// Zeltron++: A particle-in-cell code to explore relativistic plasma astrophysics
// Copyright (C) 2024 Benoit Cerutti (IPAG/CNRS) and contributors (see AUTHORS file)
// Licensed under CeCILL 2.1 License, see LICENSE for more information
//************************************************************************************//

/**
 * @file harris.hpp
 * @brief This derived class implements the classical relativistic Harris current sheet equilibrium setup to study magnetic reconnection.
 * @note The equilibrium is based on the solution found by Kirk & Skjaeraasen, ApJ 591, 366 (2003).
 */

#pragma once

#include "setups/setup.hpp"

class Harris : public Setup
{

    public:

    // Constructor
    Harris(const Grid *mygrid, Mpi *mpi, Fields *myfields, Analysis *myanalysis);

    // Declare the particle species
    std::vector<SpeciesConfig> define_species() override;

    // Initialize the fields
    void set_fields() override;

    // Initialize the particles
    void set_particles(const std::map<std::string, Particles*> &species) override;

    // Double Harris layer generator
    void double_layer(Particles *species);

    // Destructor
    ~Harris();
    
    // Layer half-thickness
    double delta;

    // Drifting particles 3-velocity
    double beta_drift;

    // Lorentz factor of the drifting particles
    double gamma_drift;

    // Dimensionless temperature of drifting particles
    double theta_drift;

    // Drifting particle number density
    double ndrift;

    // Guide field component (in units of B0)
    double guide_field;

    private:

};
