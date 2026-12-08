//************************************************************************************//
// Zeltron++: A particle-in-cell code to explore relativistic plasma astrophysics
// Copyright (C) 2024 Benoit Cerutti (IPAG/CNRS) and contributors (see AUTHORS file)
// Licensed under CeCILL 2.1 License, see LICENSE for more information
//************************************************************************************//

/**
 * @file dump.hpp
 * @brief Dump class for writing simulation data to disk, including timeseries, grid-based quantities, and particle lists.
 * @note This class also handles the writing/restoration of data for simulation checkpoints and restarts.
 */

#pragma once

#include "zeltron.hpp"
#include "mpi/mpi.hpp"
#include <cstring>
#include <fstream>
#include <filesystem>
#include <regex>

class Dump
{
    
    public:
    
    // Constructor
    Dump(const Mpi *mpi);
    
    // Find the latest checkpoint time step
    int find_restart_time();

    // Write a timeseries to disk (energies, timestep duration, etc.) and append to the file
    void timeseries(const std::vector<double> &series, const std::string &filename, const int &itime);

    // Write the grid to disk
    void grid(ZeltronArray1D<double> &xgrid, const std::string &filename, int SUB = 1, bool ghost = false);
    
    // Dump a 1D array to disk (e.g., the particle spectrum)
    void spectrum(ZeltronArray1D<double> &spectrum, const std::string &filename, const int &itime);

    // Parallel writing to disk of a subsampled multidimensional field defined on the simulation grid (e.g., fields, currents, etc.)
    void field(ZeltronArray3D<double> &field, const std::string &filename, const int &itime, bool checkpoint = false);

    // Restore a field component from checkpoint data
    void restore_field(ZeltronArray3D<double> &field, const std::string &filename, const int &itime);
    
    // Write the particles to disk
    void particles(ZeltronParticleArray<double> &particles, const int NP, const std::string &filename, const int &itime, bool checkpoint = false);
    
    // Restore particles from checkpoint data
    void restore_particles(ZeltronParticleArray<double> &particles, int &local_NP, const std::string &filename, const int &itime);
    
    // Destructor
    ~Dump();
    
    protected:
    
    // MPI
    const Mpi *m_mpi;

};
