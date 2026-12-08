//************************************************************************************//
// Zeltron++: A particle-in-cell code to explore relativistic plasma astrophysics
// Copyright (C) 2024 Benoit Cerutti (IPAG/CNRS) and contributors (see AUTHORS file)
// Licensed under CeCILL 2.1 License, see LICENSE for more information
//************************************************************************************//

/**
 * @file particles_gr.hpp
 * @brief This derivate class updates the particles momenta and positions in GR.
 */

#pragma once

#include "particles/particles.hpp"

class Particles_gr : public Particles
{

    public:

    // Constructor
    Particles_gr(const double mass, const double charge, const Fields *myfields, Currents *mycurrents, const Grid *mygrid, Mpi *mpi, int species_index = 0);

    // Update the particle momentum and deposit the currents
    void GRpush_and_deposit(const int it, ZeltronArray3D<double> &Dx, ZeltronArray3D<double> &Dy, ZeltronArray3D<double> &Dz,
                                          ZeltronArray3D<double> &Bx, ZeltronArray3D<double> &By, ZeltronArray3D<double> &Bz, Setup *setup);
    
    // Destructor
    ~Particles_gr();

    private:

};
