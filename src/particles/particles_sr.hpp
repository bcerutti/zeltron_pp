//************************************************************************************//
// Zeltron++: A particle-in-cell code to explore relativistic plasma astrophysics
// Copyright (C) 2024 Benoit Cerutti (IPAG/CNRS) and contributors (see AUTHORS file)
// Licensed under CeCILL 2.1 License, see LICENSE for more information
//************************************************************************************//

/**
 * @file particles_sr.hpp
 * @brief This derivate class updates the particles momenta and positions in flat spacetime.
 */

#pragma once

#include "particles/particles.hpp"

class Particles_sr : public Particles
{

    public:

    // Constructor
    Particles_sr(const double mass, const double charge, const Fields *myfields, Currents *mycurrents, const Grid *mygrid, Mpi *mpi, int species_index = 0);

    // Update the particle momentum and deposit the currents
    void push_and_deposit(const int it, Setup *setup);
    
    // Destructor
    ~Particles_sr();

    private:

};
