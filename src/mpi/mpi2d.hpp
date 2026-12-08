//************************************************************************************//
// Zeltron++: A particle-in-cell code to explore relativistic plasma astrophysics
// Copyright (C) 2024 Benoit Cerutti (IPAG/CNRS) and contributors (see AUTHORS file)
// Licensed under CeCILL 2.1 License, see LICENSE for more information
//************************************************************************************//

/**
 * @file mpi2d.hpp
 * @brief Derived class for 2D MPI domain decomposition and communication patterns.
 */

#pragma once

#include "mpi/mpi.hpp"

class Mpi2D : public Mpi
{

    public:

    // Constructor
    Mpi2D();

    #ifdef WITH_MPI

    // Initialize the MPI topology
    void topology() override;
    
    // Apply MPI communications for the fields
    void fields(ZeltronArray3D<double> &m_field) override;

    // Apply MPI communications for the currents
    void currents(ZeltronArray3D<double> &m_current) override;

    // Apply MPI communications for the particles
    void particles(Particles *my_particles, const Grid *my_grid) override;

    #endif
    
    // Destructor
    ~Mpi2D();

    private:

    #ifdef WITH_MPI

    // Enumerate all the directions for MPI communications
    enum all_directions {N , E , S , W , NE , SE , SW , NW , NUM_DIRECTIONS};

    // Define the buffers for MPI communications
    // Field and current buffers
    // For the edges   (4 send + 4 receive)
    // For the corners (4 send + 4 receive)
    std::array<ZeltronArray3D<double>, NUM_DIRECTIONS> fields_bufS;
    std::array<ZeltronArray3D<double>, NUM_DIRECTIONS> fields_bufR;

    // Buffers for the particles (8 send + 8 receive)
    std::array<ZeltronArray1D<double>, NUM_DIRECTIONS> particles_bufS;
    std::array<ZeltronArray1D<double>, NUM_DIRECTIONS> particles_bufR;

    #endif

};