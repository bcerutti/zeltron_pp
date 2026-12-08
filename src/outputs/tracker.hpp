//************************************************************************************//
// Zeltron++: A particle-in-cell code to explore relativistic plasma astrophysics
// Copyright (C) 2024 Benoit Cerutti (IPAG/CNRS) and contributors (see AUTHORS file)
// Licensed under CeCILL 2.1 License, see LICENSE for more information
//************************************************************************************//

/**
 * @file tracker.cpp
 * @brief Implements the Tracker class for dumping a subset of simulation particle trajectories to disk.
 * @note This is a powerful diagnostic to ultimately understand how particle acceleration proceeds.
 */

#pragma once

#include "zeltron.hpp"
#include "mpi/mpi.hpp"
#include "particles/particles.hpp"
#include <unordered_map>

class Tracker
{
public:

    // Constructor
    Tracker(Mpi *mpi, Particles *particles);

    // Initialize the particle tags and generate the list of tracked particles
    void initialize(std::string const &filename, const int it);

    // Merge the tracked data across all MPI processes
    static void merge_tracked_data(const ZeltronArray2D<double> &tracked_local_data, ZeltronArray1D<int> &local_counter, ZeltronArray3D<double> &tracked_global_time, 
                                   const int it, int psize, int prank);

    // Write the tracked particle data to disk
    void dump(ZeltronArray3D<double> &tracked_data, const std::string &filename, const int it);

    // Restore the list of tracked particles from a file after simulation restart
    void restore(const std::string &filename);

    /**
     * @brief Save the tracked particle data
     * @param particle tracked particle properties (position, momentum, weight and tag)
     * @param particle_fields electric and magnetic field components at the particle position
     * @param tracked_data array to store tracked particle data
     * @param counter counter to keep track of the number of tracked particles
     */
    KOKKOS_INLINE_FUNCTION
    static void collect_tracked_data(const double* particle, const double* particle_fields, ZeltronArray2D<double> tracked_data, ZeltronArray1D<int> counter)
    {
        // Tracked particles have non zero tags
        if (particle[7] != 0) 
        {

            int track_index = Kokkos::atomic_fetch_add(&counter(0), 1);

            // save the particle position, momentum, weight and tag
            for (int j = 0; j < 8; ++j) {
                tracked_data(track_index, j) = particle[j];
            }
            // save the electric and magnetic field components
            for (int j = 0; j < 6; ++j) {
                tracked_data(track_index, j + 8) = particle_fields[j];
            }

        }

    }

    // Destructor
    ~Tracker();
    
private:

    // MPI
    Mpi *m_mpi;

    // Particles
    Particles *m_particles;

    // Full tracked particle data on the host
    ZeltronHostArray3D<double> tracked_data_host;

    // Tracked particle data buffer on the host
    ZeltronHostArray3D<double> tracked_data_buffer;

    // Tracked particle tags on the host
    ZeltronHostArray1D<uint64_t> tracked_tags_host;

    // Map the tracked particle tags to their indices on the host
    std::unordered_map<int, uint64_t> tracked_tags_map;

    // Reshape time_track parameter to match a dump frequency
    int int_time_track = int(params.time_track / params.dump_frequency) * params.dump_frequency + 1;

};
