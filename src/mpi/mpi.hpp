//************************************************************************************//
// Zeltron++: A particle-in-cell code to explore relativistic plasma astrophysics
// Copyright (C) 2024 Benoit Cerutti (IPAG/CNRS) and contributors (see AUTHORS file)
// Licensed under CeCILL 2.1 License, see LICENSE for more information
//************************************************************************************//

/**
 * @file mpi.hpp
 * @brief MPI base class and interface for parallel communication in Zeltron++.
 * 
 * This class initializes the MPI topology and neighboring ranks.
 * It manages the MPI communications for the fields, currents, and particles.
 * The derived classes (Mpi1D, Mpi2D, Mpi3D) implement the specific MPI communication patterns for 1D, 2D, and 3D simulations, respectively.
 */

#pragma once

#include "zeltron.hpp"

// Forward declarations
class Particles;
class Grid;

class Mpi
{

    public:

    // Constructor
    Mpi();

    #ifdef WITH_MPI

    // Pure virtual functions implemented in derived classes
    // Initialize the MPI topology
    virtual void topology() = 0;
    
    // Apply MPI communications for the fields
    virtual void fields(ZeltronArray3D<double> &m_field) = 0;

    // Apply MPI communications for the currents
    virtual void currents(ZeltronArray3D<double> &m_current) = 0;

    // Apply MPI communications for the particles
    virtual void particles(Particles *my_particles, const Grid *my_grid) = 0;

    // Real functions and attributes common to all derived classes
    // Check and resize the particle buffers for MPI communications
    void check_resize_buffers(int Nparticle_buffer, ZeltronArray1D<double> &buffer);
    
    /**
     * @brief Count particles leaving the domain towards each MPI neighbor
     * 
     * @param Nout Number of particles leaving the domain towards each MPI neighbor (size 26) => output.
     * @param xpart, ypart, zpart Particle position.
     * @param xminp, xmaxp, yminp, ymaxp, zminp, zmaxp Local grid boundaries.
     * @param mpi_dim Dimensions of the MPI domain decomposition (1D, 2D, or 3D).
     */
    KOKKOS_INLINE_FUNCTION
    static void compute_Nparticle_out(ZeltronArray1D<int> Nout, double xpart, double ypart, double zpart, 
                                      double xminp, double xmaxp, double yminp, double ymaxp, double zminp, double zmaxp, int mpi_dim)
    {

        // Determine where the particle is with respect to the local domain
        // 0 if x < xminp; 1 if xminp <= x <= xmaxp; 2 if x > xmaxp
        int where_is_xpart = (xpart < xminp) ? 0 : (xpart > xmaxp) ? 2 : 1;
        int where_is_ypart = (mpi_dim > 1) ? ((ypart < yminp) ? 0 : (ypart > ymaxp) ? 2 : 1) : 0;
        int where_is_zpart = (mpi_dim > 2) ? ((zpart < zminp) ? 0 : (zpart > zmaxp) ? 2 : 1) : 0;

        // Encode the particle position into a single and unique index
        int position_index = where_is_xpart + 3 * where_is_ypart + 9 * where_is_zpart;
        
        // Atomic add to the corresponding Nout index
        Kokkos::atomic_add(&Nout(remap_neighbor_index(position_index)), 1);

    }

    // MPI topology communicator (cartesian)
    MPI_Comm comm;

    // MPI topology coordinates
    int coords[3] = {0, 0, 0};

    // MPI topology neighbors
    int neighbors[26];

    #endif

    // Reset MPI timers
    void reset_timer();

    // MPI rank
    int prank;

    // MPI size
    int psize;

    // MPI topology dimensions
    int MPI_dim;

    // Memory safety factor for the buffers
    // *Do not change this value unless you know what you are doing*
    double safety_factor = 0.5;

    // Timer Kokkos
    Kokkos::Timer timer;

    // MPI communication times
    double time_fields    = 0.0;
    double time_currents  = 0.0;
    double time_particles = 0.0;

    // Number of cells per process along the X-direction
    int NCXp;

    // Number of cells per process along the Y-direction
    int NCYp;

    // Number of cells per process along the Z-direction
    int NCZp;

    // Simulation dimensions
    int dim;

    // Spatial index boundaries
    int i_min, i_max;
    int j_min, j_max;
    int k_min, k_max;

    // Size of the spatial grid in each direction
    int size_x, size_y, size_z;

    // Destructor
    virtual ~Mpi();

    protected:

    #ifdef WITH_MPI

    /**
     * @brief Remaps the particle position index to the neighboring domain index defined in the MPI topology function
     * @note position_index = x + 3*y + 9*z
     */
    KOKKOS_INLINE_FUNCTION
    static int remap_neighbor_index(int position_index) {
        static constexpr int table[27] = {
            6, 2, 5,   // x=0,1,2 | y=0, z=0
            3, 8, 1,   // x=0,1,2 | y=1, z=0
            7, 0, 4,   // x=0,1,2 | y=2, z=0

            // z=1 (Center)
            15, 11, 14,
            12, -1, 10, // -1 if the particle remains in its domain
            16, 9, 13,

            // z=2 (Front)
            23, 19, 22,
            20, 25, 18,
            24, 17, 21
        };
        return table[position_index];
    }

    // Number of outcoming/incoming particles on the host
    ZeltronHostArray1D<int> Nparticle_out_host;
    ZeltronHostArray1D<int> Nparticle_in_host;

    // Particle counter on the device and the host
    ZeltronArray1D<int> counter;
    ZeltronHostArray1D<int> counter_host;

    #endif

};
