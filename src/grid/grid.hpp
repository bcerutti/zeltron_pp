//************************************************************************************//
// Zeltron++: A particle-in-cell code to explore relativistic plasma astrophysics
// Copyright (C) 2024 Benoit Cerutti (IPAG/CNRS) and contributors (see AUTHORS file)
// Licensed under CeCILL 2.1 License, see LICENSE for more information
//************************************************************************************//

/**
 * @file grid.hpp
 * @brief Defines the Grid class
 * 
 * Generates the global and local (MPI subdomain) Yee and nodal meshes.
 * Provides the grid spacing and time step interval computed from the CFL condition.
 * Provides a function to get the cell indices from the particle position.
 * 
 */

#pragma once

#include "zeltron.hpp"
#include "mpi/mpi.hpp"
#include "outputs/dump.hpp"

class Grid
{

    public:
    
    // Constructor
    Grid(const Mpi *mpi, Dump *dump);
    
    // Generate the grids (simulation and analysis)
    void generate();
    
    // Access the simulation time step
    double get_dt() const;

    // Access the grid spacing
    double get_dx() const;   
    double get_dy() const;   
    double get_dz() const;

    // Destructor
    ~Grid();

    // GLOBAL mesh grid defined on the nodes on the device
    ZeltronArray1D<double> xg, yg, zg;

    // LOCAL mesh grid defined on the nodes
    ZeltronArray1D<double> xgp, ygp, zgp;

    // LOCAL mesh grid defined on the Yee nodes on the device
    ZeltronArray1D<double> xyeep, yyeep, zyeep;

    // LOCAL mesh grid defined on the nodes on the host
    ZeltronHostArray1D<double> xgp_host, ygp_host, zgp_host;
    
    private:

    // Time step interval computed from the CFL condition
    double dt;

    // Grid spacing
    double dx;
    double dy;
    double dz;

    // MPI object
    const Mpi *m_mpi;

    // Dump object
    Dump *m_dump;

};
