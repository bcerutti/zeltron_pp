//************************************************************************************//
// Zeltron++: A particle-in-cell code to explore relativistic plasma astrophysics
// Copyright (C) 2024 Benoit Cerutti (IPAG/CNRS) and contributors (see AUTHORS file)
// Licensed under CeCILL 2.1 License, see LICENSE for more information
//************************************************************************************//

#include "mpi/mpi2d.hpp"
#include "grid/grid.hpp"
#include "particles/particles.hpp"

//************************************************************************************//
// Constructor
//************************************************************************************//
Mpi2D::Mpi2D()
{

    #ifdef WITH_MPI
    
    this->MPI_dim = 2;

    // Allocate the MPI buffers for the fields and currents
    // FACES
    // North
    this->fields_bufS[N] = ZeltronArray3D<double>("fields_bufSN", this->size_x, this->size_z, 2);
    this->fields_bufR[N] = ZeltronArray3D<double>("fields_bufRN", this->size_x, this->size_z, 2);
    // East
    this->fields_bufS[E] = ZeltronArray3D<double>("fields_bufSE", this->size_y, this->size_z, 2);
    this->fields_bufR[E] = ZeltronArray3D<double>("fields_bufRE", this->size_y, this->size_z, 2);
    // South
    this->fields_bufS[S] = ZeltronArray3D<double>("fields_bufSS", this->size_x, this->size_z, 2);
    this->fields_bufR[S] = ZeltronArray3D<double>("fields_bufRS", this->size_x, this->size_z, 2);
    // West
    this->fields_bufS[W] = ZeltronArray3D<double>("fields_bufSW", this->size_y, this->size_z, 2);
    this->fields_bufR[W] = ZeltronArray3D<double>("fields_bufRW", this->size_y, this->size_z, 2);

    // EDGES
    // North-East
    this->fields_bufS[NE] = ZeltronArray3D<double>("fields_bufSNE", this->size_z, 2, 2);
    this->fields_bufR[NE] = ZeltronArray3D<double>("fields_bufRNE", this->size_z, 2, 2);
    // South-East
    this->fields_bufS[SE] = ZeltronArray3D<double>("fields_bufSSE", this->size_z, 2, 2);
    this->fields_bufR[SE] = ZeltronArray3D<double>("fields_bufRSE", this->size_z, 2, 2);
    // South-West
    this->fields_bufS[SW] = ZeltronArray3D<double>("fields_bufSSW", this->size_z, 2, 2);
    this->fields_bufR[SW] = ZeltronArray3D<double>("fields_bufRSW", this->size_z, 2, 2);
    // North-West
    this->fields_bufS[NW] = ZeltronArray3D<double>("fields_bufSNW", this->size_z, 2, 2);
    this->fields_bufR[NW] = ZeltronArray3D<double>("fields_bufRNW", this->size_z, 2, 2);

    // Allocate the MPI buffers for the particles
    // Fixed size to increase performance (avoid dynamic allocation)
    // The default size is : "(1.0 + safety_factor) * PPC * Ncells * 8"
    int size_bufferX = static_cast<int>((1.0 + this->safety_factor) * params.PPC * this->size_x * 8);
    int size_bufferY = static_cast<int>((1.0 + this->safety_factor) * params.PPC * this->size_y * 8);
    int size_bufferZ = static_cast<int>((1.0 + this->safety_factor) * params.PPC * this->size_z * 8);
    // FACES
    // Send
    this->particles_bufS[N]  = ZeltronArray1D<double>("particles_bufSN" , size_bufferX * size_bufferZ);
    this->particles_bufS[E]  = ZeltronArray1D<double>("particles_bufSE" , size_bufferY * size_bufferZ);
    this->particles_bufS[S]  = ZeltronArray1D<double>("particles_bufSS" , size_bufferX * size_bufferZ);
    this->particles_bufS[W]  = ZeltronArray1D<double>("particles_bufSW" , size_bufferY * size_bufferZ);
    // Receive
    this->particles_bufR[N]  = ZeltronArray1D<double>("particles_bufRN" , size_bufferX * size_bufferZ);
    this->particles_bufR[E]  = ZeltronArray1D<double>("particles_bufRE" , size_bufferY * size_bufferZ);
    this->particles_bufR[S]  = ZeltronArray1D<double>("particles_bufRS" , size_bufferX * size_bufferZ);
    this->particles_bufR[W]  = ZeltronArray1D<double>("particles_bufRW" , size_bufferY * size_bufferZ);
    // EDGES
    // Send
    this->particles_bufS[NE] = ZeltronArray1D<double>("particles_bufSNE", size_bufferZ);
    this->particles_bufS[SE] = ZeltronArray1D<double>("particles_bufSSE", size_bufferZ);
    this->particles_bufS[SW] = ZeltronArray1D<double>("particles_bufSSW", size_bufferZ);
    this->particles_bufS[NW] = ZeltronArray1D<double>("particles_bufSNW", size_bufferZ);
    // Receive
    this->particles_bufR[NE] = ZeltronArray1D<double>("particles_bufRNE", size_bufferZ);
    this->particles_bufR[SE] = ZeltronArray1D<double>("particles_bufRSE", size_bufferZ);
    this->particles_bufR[SW] = ZeltronArray1D<double>("particles_bufRSW", size_bufferZ);
    this->particles_bufR[NW] = ZeltronArray1D<double>("particles_bufRNW", size_bufferZ);

    #endif

}

#ifdef WITH_MPI

//************************************************************************************//
// Initialize MPI topology for domain decomposition
//
//    NW----N-----NE
//    |     |     | 
//    W---prank---E
//    |     |     |
//    SW----S-----SE
//
//  Or in terms of indices
//
//   7-----0-----4
//   |     |     |
//   3---prank---1
//   |     |     |
//   6-----2-----5
//
//************************************************************************************//
void Mpi2D::topology()
{

    // MPI topology dimension
    int dims[2] = {params.NPX, params.NPY};

    // MPI topology periods
    int periods[2] = {1, 1}; // Periodic in both directions

    // MPI topology reordering
    int reorder = 0; // No reordering

    // Synchronize CUDA operations before each MPI call
    Kokkos::fence();
    
    // Creation of the dimension in each direction
    MPI_Dims_create(psize, 2, dims);

    // Creation of the cartesian communicator
    MPI_Cart_create(MPI_COMM_WORLD, 2, dims, periods, reorder, &comm);

    // Get the coordinates of the MPI rank
    MPI_Cart_coords(comm, prank, 2, coords);

    // Get the neighbors of the MPI rank
    int North = 0;
    int East  = 1;
    int South = 2;
    int West  = 3;
    int NEast = 4;
    int SEast = 5;
    int SWest = 6;
    int NWest = 7;
    
    // West-East neighbors
    MPI_Cart_shift(comm, 0, 1, &neighbors[West], &neighbors[East]);
    
    // North-South neighbors
    MPI_Cart_shift(comm, 1, 1, &neighbors[South], &neighbors[North]);

    MPI_Status status;

    // Diagonal neighbors
    // South-West
    MPI_Sendrecv(&neighbors[South], 1, MPI_INT, neighbors[East], 1, &neighbors[SWest], 1, MPI_INT, neighbors[West], 1, comm, &status);

    // North-West
    MPI_Sendrecv(&neighbors[North], 1, MPI_INT, neighbors[East], 2, &neighbors[NWest], 1, MPI_INT, neighbors[West], 2, comm, &status);

    // South-East
    MPI_Sendrecv(&neighbors[South], 1, MPI_INT, neighbors[West], 3, &neighbors[SEast], 1, MPI_INT, neighbors[East], 3, comm, &status);

    // North-East
    MPI_Sendrecv(&neighbors[North], 1, MPI_INT, neighbors[West], 4, &neighbors[NEast], 1, MPI_INT, neighbors[East], 4, comm, &status);

}

//************************************************************************************//
// Apply MPI communications for the fields
//************************************************************************************//
void Mpi2D::fields(ZeltronArray3D<double> &m_field)
{

    // Time stamp
    Kokkos::fence();
    double tfields = timer.seconds();

    // Load the number of grid cells per MPI process
    auto NCXp = this->NCXp;
    auto NCYp = this->NCYp;

    // Load the MPI buffers
    // FACES
    // send
    auto bufSN = this->fields_bufS[N];
    auto bufSE = this->fields_bufS[E];
    auto bufSS = this->fields_bufS[S];
    auto bufSW = this->fields_bufS[W];
    // receive
    auto bufRN = this->fields_bufR[N];
    auto bufRE = this->fields_bufR[E];
    auto bufRS = this->fields_bufR[S];
    auto bufRW = this->fields_bufR[W];

    // Load buffers with data to send
    // FACES
    zeltron_for("load_buffers_X", 1, NCYp+2, this->k_min, this->k_max, KOKKOS_LAMBDA(int j, int k) {
        bufSE(j, k, 0) = m_field(NCXp, j, k);
        bufSW(j, k, 0) = m_field(2   , j, k);
        bufSW(j, k, 1) = m_field(1   , j, k);
    });

    zeltron_for("load_buffers_Y", 1, NCXp+2, this->k_min, this->k_max, KOKKOS_LAMBDA(int i, int k) {
        bufSN(i, k, 0) = m_field(i, NCYp, k);
        bufSS(i, k, 0) = m_field(i, 2   , k);
        bufSS(i, k, 1) = m_field(i, 1   , k);
    });

    // Synchronize before each MPI call
    Kokkos::fence();

    MPI_Status status;

    // Send and receive data at the boundaries of the MPI domain
    // FACES
    MPI_Sendrecv(bufSN.data(), bufSN.size(), MPI_DOUBLE, neighbors[0], 1, bufRS.data(), bufRS.size(), MPI_DOUBLE, neighbors[2], 1, comm, &status);
    MPI_Sendrecv(bufSE.data(), bufSE.size(), MPI_DOUBLE, neighbors[1], 2, bufRW.data(), bufRW.size(), MPI_DOUBLE, neighbors[3], 2, comm, &status);
    MPI_Sendrecv(bufSS.data(), bufSS.size(), MPI_DOUBLE, neighbors[2], 3, bufRN.data(), bufRN.size(), MPI_DOUBLE, neighbors[0], 3, comm, &status);
    MPI_Sendrecv(bufSW.data(), bufSW.size(), MPI_DOUBLE, neighbors[3], 4, bufRE.data(), bufRE.size(), MPI_DOUBLE, neighbors[1], 4, comm, &status);

    // Update the boundary values
    // FACES
    zeltron_for("update_boundaries_X", 1, NCYp+2, this->k_min, this->k_max, KOKKOS_LAMBDA(int j, int k) {
        m_field(0     , j, k) = bufRW(j, k, 0);
        m_field(NCXp+2, j, k) = bufRE(j, k, 0);
        m_field(NCXp+1, j, k) = bufRE(j, k, 1);
    });

    zeltron_for("update_boundaries_Y", 1, NCXp+2, this->k_min, this->k_max, KOKKOS_LAMBDA(int i, int k) {
        m_field(i, 0     , k) = bufRS(i, k, 0);
        m_field(i, NCYp+2, k) = bufRN(i, k, 0);
        m_field(i, NCYp+1, k) = bufRN(i, k, 1);
    });

    // Measure duration of the fields MPI communications
    Kokkos::fence();
    this->time_fields += timer.seconds() - tfields;
    
}

//************************************************************************************//
// Apply MPI communications for the currents
//************************************************************************************//
void Mpi2D::currents(ZeltronArray3D<double> &m_current)
{

    // Time stamp
    Kokkos::fence();
    double tcurrents = timer.seconds();

    // Load the number of grid cells per MPI process
    auto NCXp = this->NCXp;
    auto NCYp = this->NCYp;

    // Load the MPI buffers
    // FACES
    auto bufSN = this->fields_bufS[N];
    auto bufRN = this->fields_bufR[N];
    auto bufSE = this->fields_bufS[E];
    auto bufRE = this->fields_bufR[E];
    auto bufSS = this->fields_bufS[S];
    auto bufRS = this->fields_bufR[S];
    auto bufSW = this->fields_bufS[W];
    auto bufRW = this->fields_bufR[W];

    // EDGES
    // send
    auto bufSNE = this->fields_bufS[NE];
    auto bufSSE = this->fields_bufS[SE];
    auto bufSSW = this->fields_bufS[SW];
    auto bufSNW = this->fields_bufS[NW];

    // receive
    auto bufRNE = this->fields_bufR[NE];
    auto bufRSE = this->fields_bufR[SE];
    auto bufRSW = this->fields_bufR[SW];
    auto bufRNW = this->fields_bufR[NW];

    // Load buffers with data to send
    // FACES
    zeltron_for("load_current_buffers_X", 1, NCYp+2, this->k_min, this->k_max, KOKKOS_LAMBDA(int j, int k) {
        bufSE(j ,k ,0) = m_current(NCXp+1, j, k);
        bufSE(j ,k ,1) = m_current(NCXp+2, j, k);

        bufSW(j, k, 0) = m_current(0, j, k);
        bufSW(j, k, 1) = m_current(1, j, k);
    });

    zeltron_for("load_current_buffers_Y", 1, NCXp+2, this->k_min, this->k_max, KOKKOS_LAMBDA(int i, int k) {
        bufSN(i, k, 0) = m_current(i, NCYp+1, k);
        bufSN(i, k, 1) = m_current(i, NCYp+2, k);

        bufSS(i, k, 0) = m_current(i, 0, k);
        bufSS(i, k, 1) = m_current(i, 1, k);
    });

    // EDGES
    zeltron_for("load_current_buffers_edges_XY", this->k_min, this->k_max, KOKKOS_LAMBDA(int k) {
        bufSNE(k, 0, 0) = m_current(NCXp+1, NCYp+1, k);
        bufSNE(k, 0, 1) = m_current(NCXp+1, NCYp+2, k);
        bufSNE(k, 1, 0) = m_current(NCXp+2, NCYp+1, k);
        bufSNE(k, 1, 1) = m_current(NCXp+2, NCYp+2, k);

        bufSSE(k, 0, 0) = m_current(NCXp+1, 0, k);
        bufSSE(k, 0, 1) = m_current(NCXp+1, 1, k);
        bufSSE(k, 1, 0) = m_current(NCXp+2, 0, k);
        bufSSE(k, 1, 1) = m_current(NCXp+2, 1, k);

        bufSSW(k, 0, 0) = m_current(0, 0, k);
        bufSSW(k, 0, 1) = m_current(0, 1, k);
        bufSSW(k, 1, 0) = m_current(1, 0, k);
        bufSSW(k, 1, 1) = m_current(1, 1, k);

        bufSNW(k, 0, 0) = m_current(0, NCYp+1, k);
        bufSNW(k, 0, 1) = m_current(0, NCYp+2, k);
        bufSNW(k, 1, 0) = m_current(1, NCYp+1, k);
        bufSNW(k, 1, 1) = m_current(1, NCYp+2, k);
    });

    // Synchronize before each MPI call
    Kokkos::fence();

    MPI_Status status;

    // Send and receive data at the boundaries of the MPI domain
    // FACES
    MPI_Sendrecv(bufSN.data(), bufSN.size(), MPI_DOUBLE, neighbors[0], 1, bufRS.data(), bufRS.size(), MPI_DOUBLE, neighbors[2], 1, comm, &status);
    MPI_Sendrecv(bufSE.data(), bufSE.size(), MPI_DOUBLE, neighbors[1], 2, bufRW.data(), bufRW.size(), MPI_DOUBLE, neighbors[3], 2, comm, &status);
    MPI_Sendrecv(bufSS.data(), bufSS.size(), MPI_DOUBLE, neighbors[2], 3, bufRN.data(), bufRN.size(), MPI_DOUBLE, neighbors[0], 3, comm, &status);
    MPI_Sendrecv(bufSW.data(), bufSW.size(), MPI_DOUBLE, neighbors[3], 4, bufRE.data(), bufRE.size(), MPI_DOUBLE, neighbors[1], 4, comm, &status);
    // EDGES
    MPI_Sendrecv(bufSNE.data(), bufSNE.size(), MPI_DOUBLE, neighbors[4], 5, bufRSW.data(), bufRSW.size(), MPI_DOUBLE, neighbors[6], 5, comm, &status);
    MPI_Sendrecv(bufSSE.data(), bufSSE.size(), MPI_DOUBLE, neighbors[5], 6, bufRNW.data(), bufRNW.size(), MPI_DOUBLE, neighbors[7], 6, comm, &status);
    MPI_Sendrecv(bufSSW.data(), bufSSW.size(), MPI_DOUBLE, neighbors[6], 7, bufRNE.data(), bufRNE.size(), MPI_DOUBLE, neighbors[4], 7, comm, &status);
    MPI_Sendrecv(bufSNW.data(), bufSNW.size(), MPI_DOUBLE, neighbors[7], 8, bufRSE.data(), bufRSE.size(), MPI_DOUBLE, neighbors[5], 8, comm, &status);

    // Update the boundary values
    // FACES
    zeltron_for("update_current_boundaries_X", 1, NCYp+2, this->k_min, this->k_max, KOKKOS_LAMBDA(int j, int k) {
        m_current(1, j, k)      += bufRW(j, k, 0);
        m_current(2, j, k)      += bufRW(j, k, 1);

        m_current(NCXp  , j, k) += bufRE(j, k, 0);
        m_current(NCXp+1, j, k) += bufRE(j, k, 1);
    });

    zeltron_for("update_current_boundaries_Y", 1, NCXp+2, this->k_min, this->k_max, KOKKOS_LAMBDA(int i, int k) {
        m_current(i, 1, k)      += bufRS(i, k, 0);
        m_current(i, 2, k)      += bufRS(i, k, 1);

        m_current(i, NCYp  , k) += bufRN(i, k, 0);
        m_current(i, NCYp+1, k) += bufRN(i, k, 1);
    });

    // EDGES
    zeltron_for("update_current_edges_Z", this->k_min, this->k_max, KOKKOS_LAMBDA(int k) {

        m_current(NCXp  , NCYp  , k) += bufRNE(k, 0, 0);
        m_current(NCXp  , NCYp+1, k) += bufRNE(k, 0, 1);
        m_current(NCXp+1, NCYp  , k) += bufRNE(k, 1, 0);
        m_current(NCXp+1, NCYp+1, k) += bufRNE(k, 1, 1);

        m_current(NCXp  , 1, k)      += bufRSE(k, 0, 0);
        m_current(NCXp  , 2, k)      += bufRSE(k, 0, 1);
        m_current(NCXp+1, 1, k)      += bufRSE(k, 1, 0);
        m_current(NCXp+1, 2, k)      += bufRSE(k, 1, 1);

        m_current(1, 1, k)           += bufRSW(k, 0, 0);
        m_current(1, 2, k)           += bufRSW(k, 0, 1);
        m_current(2, 1, k)           += bufRSW(k, 1, 0);
        m_current(2, 2, k)           += bufRSW(k, 1, 1);

        m_current(1, NCYp  , k)      += bufRNW(k, 0, 0);
        m_current(1, NCYp+1, k)      += bufRNW(k, 0, 1);
        m_current(2, NCYp  , k)      += bufRNW(k, 1, 0);
        m_current(2, NCYp+1, k)      += bufRNW(k, 1, 1);

    });

    // Measure duration of the currents MPI communications
    Kokkos::fence();
    this->time_currents += timer.seconds() - tcurrents;

}

//************************************************************************************//
// Apply MPI communications for the particles
//************************************************************************************//
void Mpi2D::particles(Particles *my_particles, const Grid *my_grid)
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
    auto NCYp = this->NCYp;
    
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

    MPI_Sendrecv(Nparticle_out_host.data() + 0, 1, MPI_INT, neighbors[0], 0, Nparticle_in_host.data() + 2, 1, MPI_INT, neighbors[2], 0, comm, &status);
    MPI_Sendrecv(Nparticle_out_host.data() + 1, 1, MPI_INT, neighbors[1], 1, Nparticle_in_host.data() + 3, 1, MPI_INT, neighbors[3], 1, comm, &status);
    MPI_Sendrecv(Nparticle_out_host.data() + 2, 1, MPI_INT, neighbors[2], 2, Nparticle_in_host.data() + 0, 1, MPI_INT, neighbors[0], 2, comm, &status);
    MPI_Sendrecv(Nparticle_out_host.data() + 3, 1, MPI_INT, neighbors[3], 3, Nparticle_in_host.data() + 1, 1, MPI_INT, neighbors[1], 3, comm, &status);
    MPI_Sendrecv(Nparticle_out_host.data() + 4, 1, MPI_INT, neighbors[4], 4, Nparticle_in_host.data() + 6, 1, MPI_INT, neighbors[6], 4, comm, &status);
    MPI_Sendrecv(Nparticle_out_host.data() + 5, 1, MPI_INT, neighbors[5], 5, Nparticle_in_host.data() + 7, 1, MPI_INT, neighbors[7], 5, comm, &status);
    MPI_Sendrecv(Nparticle_out_host.data() + 6, 1, MPI_INT, neighbors[6], 6, Nparticle_in_host.data() + 4, 1, MPI_INT, neighbors[4], 6, comm, &status);
    MPI_Sendrecv(Nparticle_out_host.data() + 7, 1, MPI_INT, neighbors[7], 7, Nparticle_in_host.data() + 5, 1, MPI_INT, neighbors[5], 7, comm, &status);

    // Update the total number of particles per process
    int m_NP_new = m_NP;

    for (int i=0; i<8; i++)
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
    for (int i = 0; i < 8; ++i) {
        this->check_resize_buffers(Nparticle_out_host(i), this->particles_bufS[i]);
    }

    // RECEIVED
    for (int i = 0; i < 8; ++i) {
        this->check_resize_buffers(Nparticle_in_host(i), this->particles_bufR[i]);
    }

    //--------------------------------------------------------------------------------//

    // Call the sending buffers
    auto bufSN   = this->particles_bufS[N];
    auto bufSE   = this->particles_bufS[E];
    auto bufSS   = this->particles_bufS[S];
    auto bufSW   = this->particles_bufS[W];
    auto bufSNE  = this->particles_bufS[NE];
    auto bufSSE  = this->particles_bufS[SE];
    auto bufSSW  = this->particles_bufS[SW];
    auto bufSNW  = this->particles_bufS[NW];

    // Collect all sending buffers into an array
    ZeltronArray1D<double> all_send_buffers[] = {bufSN , bufSE , bufSS , bufSW , bufSNE , bufSSE , bufSSW , bufSNW};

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
        auto yminp = ygp(1);
        auto ymaxp = ygp(NCYp + 1);

        // Check all directions
        int where_is_xp = (xp < xminp) ? 0 : (xp > xmaxp) ? 2 : 1;
        int where_is_yp = (yp < yminp) ? 0 : (yp > ymaxp) ? 2 : 1;

        // Encode the particle position into a single and unique index
        int position_index = where_is_xp + 3 * where_is_yp;

        // Remap onto the MPI topology
        int buffer_index = remap_neighbor_index(position_index);

        // Check if the particle is leaving the global domain
        bool is_xmin = xp < xmin;
        bool is_xmax = xp > xmax;
        bool is_ymin = yp < ymin;
        bool is_ymax = yp > ymax;
        bool is_zmin = (dim > 2) ? (zp < zmin) : false;
        bool is_zmax = (dim > 2) ? (zp > zmax) : false;

        if (buffer_index == 8) // The particle remains in the subdomain
        {
            int index_remain = Kokkos::atomic_fetch_add(&counter(8), 1);

            for (int j = 0; j < 8; j++) {
                m_particles_new(index_remain, j) = m_particles(i, j) + (j == 2) * (is_zmin * (zmax - zmin) - is_zmax * (zmax - zmin));
            }
        }
        else // The particles escapes the subdomain
        {
            // Update the corresponding counter
            int index = Kokkos::atomic_fetch_add(&counter(buffer_index), 1);

            // Fill the corresponding buffer
            for (int j = 0; j < 8; j++) {
                all_send_buffers[buffer_index](index * 8 + j) = m_particles(i, j) + (j == 0) * (is_xmin * (xmax - xmin) - is_xmax * (xmax - xmin))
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
    auto bufRN   = this->particles_bufR[N];
    auto bufRE   = this->particles_bufR[E];
    auto bufRS   = this->particles_bufR[S];
    auto bufRW   = this->particles_bufR[W];
    auto bufRNE  = this->particles_bufR[NE];
    auto bufRSE  = this->particles_bufR[SE];
    auto bufRSW  = this->particles_bufR[SW];
    auto bufRNW  = this->particles_bufR[NW];

    // Synchronize before MPI call
    Kokkos::fence();

    MPI_Sendrecv(bufSN.data()  , Nparticle_out_host(0)*8, MPI_DOUBLE, neighbors[0], 1, bufRS.data()  , Nparticle_in_host(2)*8, MPI_DOUBLE, neighbors[2], 1, comm, &status);
    MPI_Sendrecv(bufSE.data()  , Nparticle_out_host(1)*8, MPI_DOUBLE, neighbors[1], 2, bufRW.data()  , Nparticle_in_host(3)*8, MPI_DOUBLE, neighbors[3], 2, comm, &status);
    MPI_Sendrecv(bufSS.data()  , Nparticle_out_host(2)*8, MPI_DOUBLE, neighbors[2], 3, bufRN.data()  , Nparticle_in_host(0)*8, MPI_DOUBLE, neighbors[0], 3, comm, &status);
    MPI_Sendrecv(bufSW.data()  , Nparticle_out_host(3)*8, MPI_DOUBLE, neighbors[3], 4, bufRE.data()  , Nparticle_in_host(1)*8, MPI_DOUBLE, neighbors[1], 4, comm, &status);
    MPI_Sendrecv(bufSNE.data() , Nparticle_out_host(4)*8, MPI_DOUBLE, neighbors[4], 5, bufRSW.data() , Nparticle_in_host(6)*8, MPI_DOUBLE, neighbors[6], 5, comm, &status);
    MPI_Sendrecv(bufSSE.data() , Nparticle_out_host(5)*8, MPI_DOUBLE, neighbors[5], 6, bufRNW.data() , Nparticle_in_host(7)*8, MPI_DOUBLE, neighbors[7], 6, comm, &status);
    MPI_Sendrecv(bufSSW.data() , Nparticle_out_host(6)*8, MPI_DOUBLE, neighbors[6], 7, bufRNE.data() , Nparticle_in_host(4)*8, MPI_DOUBLE, neighbors[4], 7, comm, &status);
    MPI_Sendrecv(bufSNW.data() , Nparticle_out_host(7)*8, MPI_DOUBLE, neighbors[7], 8, bufRSE.data() , Nparticle_in_host(5)*8, MPI_DOUBLE, neighbors[5], 8, comm, &status);

    //--------------------------------------------------------------------------------//
    // Step 4: Update the new particle array with the received particles
    //--------------------------------------------------------------------------------//

    int Ntemp = counter_host(8);

    // Collect all received buffers into an array
    ZeltronArray1D<double> all_recv_buffers[] = {bufRN , bufRE , bufRS , bufRW , bufRNE , bufRSE , bufRSW , bufRNW};

    // Loop over each buffer and stich them to the particle array
    for (int ibuff = 0; ibuff < 8; ++ibuff)
    {

        zeltron_for("add_Allbuffers", 0, Nparticle_in_host(ibuff), 0, 8, KOKKOS_LAMBDA(int i, int j) 
        {
            m_particles_new(Ntemp + i, j) = all_recv_buffers[ibuff](i * 8 + j);
        });
        
        Ntemp += Nparticle_in_host(ibuff);
        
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

#endif // WITH_MPI

//************************************************************************************//
// Destructor
//************************************************************************************//
Mpi2D::~Mpi2D()
{
    
}