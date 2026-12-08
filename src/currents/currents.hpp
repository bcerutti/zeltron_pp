//************************************************************************************//
// Zeltron++: A particle-in-cell code to explore relativistic plasma astrophysics
// Copyright (C) 2024 Benoit Cerutti (IPAG/CNRS) and contributors (see AUTHORS file)
// Licensed under CeCILL 2.1 License, see LICENSE for more information
//************************************************************************************//

/**
 * @file currents.hpp
 * @brief Defines the Currents class responsible for managing the current and charge density arrays,
 *        including resetting, applying boundary conditions, matching MPI boundaries, and filtering (if applicable).
 */

#pragma once

#include "zeltron.hpp"
#include "grid/grid.hpp"
#include "mpi/mpi.hpp"

// Forward declaration
class Setup;

class Currents
{

    public:

    // Constructor
    Currents(const Grid *mygrid, Mpi *mpi);

    // Reset the currents
    void reset();

    // Compute half-step currents for GRPIC simulations
    void half();

    // Apply boundary conditions: add and match the contributions from neighboring MPI domains
    void boundary_conditions(Setup *setup);

    // Match the currents at the MPI boundaries
    void match_boundaries(ZeltronArray3D<double> &m_current, Setup *setup);

    //Filter the currents (if applicable)
    void filter_currents(Setup *setup);

    // Isotropic digital filter based on Birdsall & Langdon, "Plasma Physics via Computer Simulation", 1985
    void digital_filter(ZeltronArray3D<double> &m_current, Setup *setup);

    // Destructor
    ~Currents();

    // Components of the current densities defined on the Yee lattice and on the device
    ZeltronArray3D<double> m_Jx , m_Jy , m_Jz;
    ZeltronArray3D<double> m_Jx0, m_Jy0, m_Jz0; // For storing previous time step currents (GRPIC only)
    ZeltronArray3D<double> m_Jx1, m_Jy1, m_Jz1; // For storing the full time step currents (GRPIC only)

    // Charge density on defined on the device
    ZeltronArray3D<double> m_rho;

    private:

    // Grid
    const Grid *m_grid;

    // MPI
    Mpi *m_mpi;

    // Temporary array for digital filtering (if applicable)
    ZeltronArray3D<double> filtered_current; 

};
