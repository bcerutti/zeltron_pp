//************************************************************************************//
// Zeltron++: A particle-in-cell code to explore relativistic plasma astrophysics
// Copyright (C) 2024 Benoit Cerutti (IPAG/CNRS) and contributors (see AUTHORS file)
// Licensed under CeCILL 2.1 License, see LICENSE for more information
//************************************************************************************//

#include "mpi/mpi1d.hpp"
#include "grid/grid.hpp"
#include "particles/particles.hpp"

//************************************************************************************//
// Constructor
//************************************************************************************//
Mpi1D::Mpi1D()
{

    #ifdef WITH_MPI
    
    this->MPI_dim = 1;

    // Allocate the MPI buffers for the fields and currents
    // FACES
    // East
    this->fields_bufS[E] = ZeltronArray3D<double>("fields_bufSE", this->size_y, this->size_z, 2);
    this->fields_bufR[E] = ZeltronArray3D<double>("fields_bufRE", this->size_y, this->size_z, 2);
    // West
    this->fields_bufS[W] = ZeltronArray3D<double>("fields_bufSW", this->size_y, this->size_z, 2);
    this->fields_bufR[W] = ZeltronArray3D<double>("fields_bufRW", this->size_y, this->size_z, 2);

    // Allocate the MPI buffers for the particles
    // Fixed size to increase performance (avoid dynamic allocation)
    // The default size is : "(1.0 + safety_factor) * PPC * Ncells * 8"
    int size_bufferX = static_cast<int>((1.0 + this->safety_factor) * params.PPC * this->size_x * 8);
    int size_bufferY = static_cast<int>((1.0 + this->safety_factor) * params.PPC * this->size_y * 8);
    int size_bufferZ = static_cast<int>((1.0 + this->safety_factor) * params.PPC * this->size_z * 8);
    // FACES
    // Send
    this->particles_bufS[E]  = ZeltronArray1D<double>("particles_bufSE" , size_bufferY * size_bufferZ);
    this->particles_bufS[W]  = ZeltronArray1D<double>("particles_bufSW" , size_bufferY * size_bufferZ);
    // Receive
    this->particles_bufR[E]  = ZeltronArray1D<double>("particles_bufRE" , size_bufferY * size_bufferZ);
    this->particles_bufR[W]  = ZeltronArray1D<double>("particles_bufRW" , size_bufferY * size_bufferZ);

    #endif

}

#ifdef WITH_MPI

//************************************************************************************//
// Initialize MPI topology for domain decomposition
//
//    W---prank---E
//
//  Or in terms of indices
//
//    6---prank---5
//
//************************************************************************************//
void Mpi1D::topology()
{

    // MPI topology dimension
    int dims[1] = {params.NPX};

    // MPI topology periods
    int periods[1] = {1}; // Periodic

    // MPI topology reordering
    int reorder = 0; // No reordering

    // Synchronize CUDA operations before each MPI call
    Kokkos::fence();
    
    // Creation of the dimension in each direction
    MPI_Dims_create(psize, 1, dims);

    // Creation of the cartesian communicator
    MPI_Cart_create(MPI_COMM_WORLD, 1, dims, periods, reorder, &comm);

    // Get the coordinates of the MPI rank
    MPI_Cart_coords(comm, prank, 1, coords);

    // Get the neighbors of the MPI rank
    int East  = 5;
    int West  = 6;
    
    // West-East neighbors
    MPI_Cart_shift(comm, 0, 1, &neighbors[West], &neighbors[East]);

}

//************************************************************************************//
// Apply MPI communications for the fields
//************************************************************************************//
void Mpi1D::fields(ZeltronArray3D<double> &m_field)
{

    // Time stamp
    Kokkos::fence();
    double tfields = timer.seconds();

    // Load the number of grid cells per MPI process
    auto NCXp = this->NCXp;

    // Load the MPI buffers
    // FACES
    // send
    auto bufSE = this->fields_bufS[E];
    auto bufSW = this->fields_bufS[W];
    // receive
    auto bufRE = this->fields_bufR[E];
    auto bufRW = this->fields_bufR[W];

    // Load buffers with data to send
    // FACES
    zeltron_for("load_buffers_X", this->j_min, this->j_max, this->k_min, this->k_max, KOKKOS_LAMBDA(int j, int k) {
        bufSE(j, k, 0) = m_field(NCXp, j, k);
        bufSW(j, k, 0) = m_field(2   , j, k);
        bufSW(j, k, 1) = m_field(1   , j, k);
    });

    // Synchronize before each MPI call
    Kokkos::fence();

    MPI_Status status;

    // Send and receive data at the boundaries of the MPI domain
    // FACES
    MPI_Sendrecv(bufSE.data(), bufSE.size(), MPI_DOUBLE, neighbors[5], 1, bufRW.data(), bufRW.size(), MPI_DOUBLE, neighbors[6], 1, comm, &status);
    MPI_Sendrecv(bufSW.data(), bufSW.size(), MPI_DOUBLE, neighbors[6], 2, bufRE.data(), bufRE.size(), MPI_DOUBLE, neighbors[5], 2, comm, &status);

    // Update the boundary values
    // FACES
    zeltron_for("update_boundaries_X", this->j_min, this->j_max, this->k_min, this->k_max, KOKKOS_LAMBDA(int j, int k) {
        m_field(0     , j, k) = bufRW(j, k, 0);
        m_field(NCXp+2, j, k) = bufRE(j, k, 0);
        m_field(NCXp+1, j, k) = bufRE(j, k, 1);
    });

    // Measure duration of the fields MPI communications
    Kokkos::fence();
    this->time_fields += timer.seconds() - tfields;

}

//************************************************************************************//
// Apply MPI communications for the currents
//************************************************************************************//
void Mpi1D::currents(ZeltronArray3D<double> &m_current)
{

    // Time stamp
    Kokkos::fence();
    double tcurrents = timer.seconds();

    // Load the number of grid cells per MPI process
    auto NCXp = this->NCXp;

    // Load the MPI buffers
    // FACES
    auto bufSE = this->fields_bufS[E];
    auto bufRE = this->fields_bufR[E];
    auto bufSW = this->fields_bufS[W];
    auto bufRW = this->fields_bufR[W];

    // Load buffers with data to send
    // FACES
    zeltron_for("load_current_buffers_X", this->j_min, this->j_max, this->k_min, this->k_max, KOKKOS_LAMBDA(int j, int k) {
        bufSE(j ,k ,0) = m_current(NCXp+1, j, k);
        bufSE(j ,k ,1) = m_current(NCXp+2, j, k);

        bufSW(j, k, 0) = m_current(0, j, k);
        bufSW(j, k, 1) = m_current(1, j, k);
    });

    // Synchronize before each MPI call
    Kokkos::fence();

    MPI_Status status;

    // Send and receive data at the boundaries of the MPI domain
    // FACES
    MPI_Sendrecv(bufSE.data(), bufSE.size(), MPI_DOUBLE, neighbors[5], 1, bufRW.data(), bufRW.size(), MPI_DOUBLE, neighbors[6], 1, comm, &status);
    MPI_Sendrecv(bufSW.data(), bufSW.size(), MPI_DOUBLE, neighbors[6], 2, bufRE.data(), bufRE.size(), MPI_DOUBLE, neighbors[5], 2, comm, &status);

    // Update the boundary values
    // FACES
    zeltron_for("update_current_boundaries_X", this->j_min, this->j_max, this->k_min, this->k_max, KOKKOS_LAMBDA(int j, int k) {
        m_current(1, j, k)      += bufRW(j, k, 0);
        m_current(2, j, k)      += bufRW(j, k, 1);

        m_current(NCXp  , j, k) += bufRE(j, k, 0);
        m_current(NCXp+1, j, k) += bufRE(j, k, 1);
    });

    // Measure duration of the currents MPI communications
    Kokkos::fence();
    this->time_currents += timer.seconds() - tcurrents;
}

//************************************************************************************//
// Apply MPI communications for the particles
//************************************************************************************//
void Mpi1D::particles(Particles *my_particles, const Grid *my_grid)
{

    // Time stamp
    Kokkos::fence();
    double tparticles = timer.seconds();

    // Copy the parameters on the device
    auto dparams = params;

    // Load simulation dimension
    auto dim = this->dim;

    // Load the number of grid cells per MPI process
    auto NCXp = this->NCXp;

    // Load the grid points
    auto xgp = my_grid->xgp;
    auto ygp = my_grid->ygp;
    auto zgp = my_grid->zgp;

    // Load the number of particles per process
    int m_NP = my_particles->m_NP;

    // Load the particle array
    auto m_particles = my_particles->m_particles;
    auto m_particles_new = my_particles->m_particles_buffer;

    // Load Nparticle_out
    auto Nparticle_out = my_particles->Nparticle_out;

    // Copy Nparticle_out on the host
    auto Nparticle_out_host = this->Nparticle_out_host;
    Kokkos::deep_copy(Nparticle_out_host, Nparticle_out);

    // Number of particles RECEIVED by each neighbor
    auto Nparticle_in_host = this->Nparticle_in_host;

    //--------------------------------------------------------------------------------//
    // Step 1: Exchange the number of particles to send to each neighbor
    //--------------------------------------------------------------------------------//

    // Synchronize before MPI call
    Kokkos::fence();

    MPI_Status status;

    MPI_Sendrecv(Nparticle_out_host.data() + 5, 1, MPI_INT, neighbors[5], 1, Nparticle_in_host.data() + 6, 1, MPI_INT, neighbors[6], 1, comm, &status);
    MPI_Sendrecv(Nparticle_out_host.data() + 6, 1, MPI_INT, neighbors[6], 2, Nparticle_in_host.data() + 5, 1, MPI_INT, neighbors[5], 2, comm, &status);

    // Update the total number of particles per process
    int m_NP_new = m_NP;

    for (int i=5; i<7; i++)
    {
        m_NP_new += Nparticle_in_host(i);
        m_NP_new -= Nparticle_out_host(i);
    }

    // New particle array size if memory overflow
    int new_size = static_cast<int>((1.0 + this->safety_factor) * m_NP_new);

    // Check the particle_new size and resize if necessary
    if (m_NP_new > my_particles->m_particles.extent(0))
    {
        Kokkos::resize(my_particles->m_particles_buffer, new_size, 8);
        m_particles_new = my_particles->m_particles_buffer;
    }

    //--------------------------------------------------------------------------------//
    // Step 2: fill the buffers with the particles to send to each neighbor
    //--------------------------------------------------------------------------------//

    // Check particle buffer size and resize if necessary
    // SENT
    this->check_resize_buffers(Nparticle_out_host(5), this->particles_bufS[E]);
    this->check_resize_buffers(Nparticle_out_host(6), this->particles_bufS[W]);

    // RECEIVED
    this->check_resize_buffers(Nparticle_in_host(5), this->particles_bufR[E]);
    this->check_resize_buffers(Nparticle_in_host(6), this->particles_bufR[W]);

    //--------------------------------------------------------------------------------//

    // Call the sending buffers
    auto bufSE   = this->particles_bufS[E];
    auto bufSW   = this->particles_bufS[W];

    // Collect all sending buffers into an array
    ZeltronArray1D<double> all_send_buffers[] = {bufSE , bufSW};

    // Initialize counter
    auto counter = this->counter;
    Kokkos::deep_copy(counter, 0); 
    
    // Global boundaries
    auto xmin = dparams.xmin;
    auto xmax = dparams.xmax;
    auto ymin = dparams.ymin;
    auto ymax = dparams.ymax;
    auto zmin = dparams.zmin;
    auto zmax = dparams.zmax;

    // Fill the buffers
    zeltron_for("fill_particle_buffers", 0, m_NP, KOKKOS_LAMBDA(int i) {

        double xp = m_particles(i, 0);
        double yp = m_particles(i, 1);
        double zp = m_particles(i, 2);

        // Local boundaries
        auto xminp = xgp(1);
        auto xmaxp = xgp(NCXp + 1);

        // Check all directions
        int where_is_xp = (xp < xminp) ? 0 : (xp > xmaxp) ? 2 : 1;

        // Encode the particle position into a single and unique index
        int position_index = where_is_xp;

        // Remap onto the MPI topology
        int buffer_index = remap_neighbor_index(position_index);

        // Check if the particle is crossing the global boundaries
        bool is_xmin = xp < xmin;
        bool is_xmax = xp > xmax;
        bool is_ymin = (dim > 1) ? (yp < ymin) : false;
        bool is_ymax = (dim > 1) ? (yp > ymax) : false;
        bool is_zmin = (dim > 2) ? (zp < zmin) : false;
        bool is_zmax = (dim > 2) ? (zp > zmax) : false;

        if (buffer_index == 2) // The particle remains in the subdomain
        {
            int index_remain = Kokkos::atomic_fetch_add(&counter(2), 1);

            for (int j = 0; j < 8; j++) {
                m_particles_new(index_remain, j) = m_particles(i, j) + (j == 1) * (is_ymin * (ymax - ymin) - is_ymax * (ymax - ymin)) 
                                                                     + (j == 2) * (is_zmin * (zmax - zmin) - is_zmax * (zmax - zmin));
            }
        }
        else // The particles escapes the subdomain
        {
            // Update the corresponding counter
            int index = Kokkos::atomic_fetch_add(&counter(buffer_index), 1);

            // Fill the corresponding buffer
            for (int j = 0; j < 8; j++) {
                all_send_buffers[buffer_index - 5](index * 8 + j) = m_particles(i, j) + (j == 0) * (is_xmin * (xmax - xmin) - is_xmax * (xmax - xmin))
                                                                                      + (j == 1) * (is_ymin * (ymax - ymin) - is_ymax * (ymax - ymin)) 
                                                                                      + (j == 2) * (is_zmin * (zmax - zmin) - is_zmax * (zmax - zmin));
            }
        }

    });

    // Copy the counter on the host
    auto counter_host = this->counter_host;
    Kokkos::deep_copy(counter_host, counter);

    //--------------------------------------------------------------------------------//
    // Step 3: Exchange particles between neighbors
    //--------------------------------------------------------------------------------//

    // Call the receiving buffers
    auto bufRE   = this->particles_bufR[E];
    auto bufRW   = this->particles_bufR[W];

    // Synchronize before MPI call
    Kokkos::fence();

    MPI_Sendrecv(bufSE.data(), Nparticle_out_host(5)*8, MPI_DOUBLE, neighbors[5], 1, bufRW.data(), Nparticle_in_host(6)*8, MPI_DOUBLE, neighbors[6], 1, comm, &status);
    MPI_Sendrecv(bufSW.data(), Nparticle_out_host(6)*8, MPI_DOUBLE, neighbors[6], 2, bufRE.data(), Nparticle_in_host(5)*8, MPI_DOUBLE, neighbors[5], 2, comm, &status);

    //--------------------------------------------------------------------------------//
    // Step 4: Update the new particle array with the received particles
    //--------------------------------------------------------------------------------//

    int Ntemp = counter_host(2);

    // Collect all received buffers into an array
    ZeltronArray1D<double> all_recv_buffers[] = {bufRE, bufRW};

    // Loop over each buffer and stich them to the particle array
    for (int ibuff = 0; ibuff < 2; ++ibuff)
    {

        zeltron_for("add_Allbuffers", 0, Nparticle_in_host(ibuff + 5), 0, 8, KOKKOS_LAMBDA(int i, int j) 
        {
            m_particles_new(Ntemp + i, j) = all_recv_buffers[ibuff](i * 8 + j);
        });
        
        Ntemp += Nparticle_in_host(ibuff + 5);
        
    }

    //--------------------------------------------------------------------------------//
    // Step 5: Copy and update the particle array
    //--------------------------------------------------------------------------------//
    
    // Check the particle size and resize if necessary
    if (m_NP_new > my_particles->m_particles.extent(0))
    {
        Kokkos::resize(my_particles->m_particles, new_size, 8);
        m_particles = my_particles->m_particles;
    }

    // Copy the new particle array back to the original particle array
    zeltron_for("update_particles", 0, m_NP_new, KOKKOS_LAMBDA(int i) 
    {
        for (int j = 0; j < 8; j++) {
            m_particles(i, j) = m_particles_new(i, j);
        }
    });

    // Update the new number of particles
    my_particles->m_NP = m_NP_new;

    // Measure duration of the particles MPI communications
    Kokkos::fence();
    this->time_particles += timer.seconds() - tparticles;

}

#endif

//************************************************************************************//
// Destructor
//************************************************************************************//
Mpi1D::~Mpi1D()
{

}