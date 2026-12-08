//************************************************************************************//
// Zeltron++: A particle-in-cell code to explore relativistic plasma astrophysics
// Copyright (C) 2024 Benoit Cerutti (IPAG/CNRS) and contributors (see AUTHORS file)
// Licensed under CeCILL 2.1 License, see LICENSE for more information
//************************************************************************************//

#include "mpi/mpi.hpp"

//************************************************************************************//
// Constructor
//************************************************************************************//
Mpi::Mpi()
{

    #ifdef WITH_MPI

    // Number of cells per MPI process along the X- and Y- and Z-directions
    this->NCXp = params.NCX / params.NPX;
    this->NCYp = params.NCY / params.NPY;
    this->NCZp = params.NCZ / params.NPZ;

    // Assignment of the MPI ranks and size
    MPI_Comm_rank(MPI_COMM_WORLD, &prank);
    MPI_Comm_size(MPI_COMM_WORLD, &psize);

    // Number of outcoming/incoming particles
    this->Nparticle_out_host = ZeltronHostArray1D<int>("Nparticle_out_host", 26);
    this->Nparticle_in_host  = ZeltronHostArray1D<int>("Nparticle_in_host" , 26);

    // Particle counter and the device and the host
    this->counter      = ZeltronArray1D<int>("counter", 27);
    this->counter_host = ZeltronHostArray1D<int>("counter_host", 27);

    #else
    
    // If single device/node
    this->prank = 0;
    this->psize = 1;

    this->MPI_dim = 0;

    this->NCXp = params.NCX;
    this->NCYp = params.NCY;
    this->NCZp = params.NCZ;

    #endif

    // Pick the dimensions of the simulation
    if (params.NCZ > 1) {
        this->dim = 3;
    } else if (params.NCY > 1) {
        this->dim = 2;
    } else {
        this->dim = 1;
    }

    // Spatial index boundaries
    this->i_min = 1;
    this->i_max = NCXp+2;

    this->j_min = (this->dim > 1) ? 1 : 0;
    this->j_max = (this->dim > 1) ? NCYp+2 : 1;

    this->k_min = (this->dim > 2) ? 1 : 0;
    this->k_max = (this->dim > 2) ? NCZp+2 : 1;

    // Size of the spatial grid in each direction
    this->size_x = NCXp + 3;
    this->size_y = (this->dim > 1) ? (NCYp + 3) : 1;
    this->size_z = (this->dim > 2) ? (NCZp + 3) : 1;

}

#ifdef WITH_MPI

// Check and resize the particle buffers for MPI communications
void Mpi::check_resize_buffers(int Nparticle_buffer, ZeltronArray1D<double> &buffer)
{

    int size_buffer = Nparticle_buffer * 8;

    if (size_buffer > buffer.extent(0))
    {
        // Resize the buffers
        int new_size_buffer = static_cast<int>((1.0 + this->safety_factor) * size_buffer);
        Kokkos::resize(buffer, new_size_buffer);
    }

}

#endif // WITH_MPI

//************************************************************************************//
/**
 * @brief Reset the MPI communication timers for fields, currents, and particles.
 */
//************************************************************************************//
void Mpi::reset_timer()
{
    this->time_fields    = 0.0;
    this->time_currents  = 0.0;
    this->time_particles = 0.0;
}

//************************************************************************************//
// Destructor
//************************************************************************************//
Mpi::~Mpi()
{
    
}