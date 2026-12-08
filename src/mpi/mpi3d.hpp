//************************************************************************************//
// Zeltron++: A particle-in-cell code to explore relativistic plasma astrophysics
// Copyright (C) 2024 Benoit Cerutti (IPAG/CNRS) and contributors (see AUTHORS file)
// Licensed under CeCILL 2.1 License, see LICENSE for more information
//************************************************************************************//

/**
 * @file mpi3d.hpp
 * @brief Derived class for 3D MPI domain decomposition and communication patterns.
 */

#pragma once

#include "mpi/mpi.hpp"

class Mpi3D : public Mpi
{

    public:

    // Constructor
    Mpi3D();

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
    ~Mpi3D();

    private:

    #ifdef WITH_MPI

    // Enumerate all the directions for MPI communications
    enum all_directions {BN, BE, BS, BW, BNE, BSE, BSW, BNW, B, // Back
                         N , E , S , W , NE , SE , SW , NW ,    // Center
                         FN, FE, FS, FW, FNE, FSE, FSW, FNW, F, // Front
                         NUM_DIRECTIONS};
    
    // Define the buffers for MPI communications
    // Field and current buffers
    // For the faces   (6 send  + 6 receive)
    // For the edges   (12 send + 12 receive)
    // For the corners (8 send  + 8 receive)
    std::array<ZeltronArray3D<double>, NUM_DIRECTIONS> fields_bufS;
    std::array<ZeltronArray3D<double>, NUM_DIRECTIONS> fields_bufR;

    // Buffers for the particles (26 send + 26 receive)
    std::array<ZeltronArray1D<double>, NUM_DIRECTIONS> particles_bufS;
    std::array<ZeltronArray1D<double>, NUM_DIRECTIONS> particles_bufR;

    #endif

};
