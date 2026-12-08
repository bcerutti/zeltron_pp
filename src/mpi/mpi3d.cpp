//************************************************************************************//
// Zeltron++: A particle-in-cell code to explore relativistic plasma astrophysics
// Copyright (C) 2024 Benoit Cerutti (IPAG/CNRS) and contributors (see AUTHORS file)
// Licensed under CeCILL 2.1 License, see LICENSE for more information
//************************************************************************************//

#include "mpi/mpi3d.hpp"
#include "grid/grid.hpp"
#include "particles/particles.hpp"

//************************************************************************************//
// Constructor
//************************************************************************************//
Mpi3D::Mpi3D()
{

    #ifdef WITH_MPI
    
    this->MPI_dim = 3;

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
    // Front
    this->fields_bufS[F] = ZeltronArray3D<double>("fields_bufSF", this->size_x, this->size_y, 2);
    this->fields_bufR[F] = ZeltronArray3D<double>("fields_bufRF", this->size_x, this->size_y, 2);
    // Back
    this->fields_bufS[B] = ZeltronArray3D<double>("fields_bufSB", this->size_x, this->size_y, 2);
    this->fields_bufR[B] = ZeltronArray3D<double>("fields_bufRB", this->size_x, this->size_y, 2);

    // EDGES
    // Back-North
    this->fields_bufS[BN] = ZeltronArray3D<double>("fields_bufSBN", this->size_x, 2, 2);
    this->fields_bufR[BN] = ZeltronArray3D<double>("fields_bufRBN", this->size_x, 2, 2);
    // Back-East
    this->fields_bufS[BE] = ZeltronArray3D<double>("fields_bufSBE", this->size_y, 2, 2);
    this->fields_bufR[BE] = ZeltronArray3D<double>("fields_bufRBE", this->size_y, 2, 2);
    // Back-South
    this->fields_bufS[BS] = ZeltronArray3D<double>("fields_bufSBS", this->size_x, 2, 2);
    this->fields_bufR[BS] = ZeltronArray3D<double>("fields_bufRBS", this->size_x, 2, 2);
    // Back-West
    this->fields_bufS[BW] = ZeltronArray3D<double>("fields_bufSBW", this->size_y, 2, 2);
    this->fields_bufR[BW] = ZeltronArray3D<double>("fields_bufRBW", this->size_y, 2, 2);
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
    // Front-North
    this->fields_bufS[FN] = ZeltronArray3D<double>("fields_bufSFN", this->size_x, 2, 2);
    this->fields_bufR[FN] = ZeltronArray3D<double>("fields_bufRFN", this->size_x, 2, 2);
    // Front-East
    this->fields_bufS[FE] = ZeltronArray3D<double>("fields_bufSFE", this->size_y, 2, 2);
    this->fields_bufR[FE] = ZeltronArray3D<double>("fields_bufRFE", this->size_y, 2, 2);
    // Front-South
    this->fields_bufS[FS] = ZeltronArray3D<double>("fields_bufSFS", this->size_x, 2, 2);
    this->fields_bufR[FS] = ZeltronArray3D<double>("fields_bufRFS", this->size_x, 2, 2);
    // Front-West
    this->fields_bufS[FW] = ZeltronArray3D<double>("fields_bufSFW", this->size_y, 2, 2);
    this->fields_bufR[FW] = ZeltronArray3D<double>("fields_bufRFW", this->size_y, 2, 2);

    // CORNERS
    // Back-North-East
    this->fields_bufS[BNE] = ZeltronArray3D<double>("fields_bufSBNE", 2, 2, 2);
    this->fields_bufR[BNE] = ZeltronArray3D<double>("fields_bufRBNE", 2, 2, 2);
    // Back-South-East
    this->fields_bufS[BSE] = ZeltronArray3D<double>("fields_bufSBSE", 2, 2, 2);
    this->fields_bufR[BSE] = ZeltronArray3D<double>("fields_bufRBSE", 2, 2, 2);
    // Back-South-West
    this->fields_bufS[BSW] = ZeltronArray3D<double>("fields_bufSBSW", 2, 2, 2);
    this->fields_bufR[BSW] = ZeltronArray3D<double>("fields_bufRBSW", 2, 2, 2);
    // Back-North-West
    this->fields_bufS[BNW] = ZeltronArray3D<double>("fields_bufSBNW", 2, 2, 2);
    this->fields_bufR[BNW] = ZeltronArray3D<double>("fields_bufRBNW", 2, 2, 2);
    // Front-North-East
    this->fields_bufS[FNE] = ZeltronArray3D<double>("fields_bufSFNE", 2, 2, 2);
    this->fields_bufR[FNE] = ZeltronArray3D<double>("fields_bufRFNE", 2, 2, 2);
    // Front-South-East
    this->fields_bufS[FSE] = ZeltronArray3D<double>("fields_bufSFSE", 2, 2, 2);
    this->fields_bufR[FSE] = ZeltronArray3D<double>("fields_bufRFSE", 2, 2, 2);
    // Front-South-West
    this->fields_bufS[FSW] = ZeltronArray3D<double>("fields_bufSFSW", 2, 2, 2);
    this->fields_bufR[FSW] = ZeltronArray3D<double>("fields_bufRFSW", 2, 2, 2);
    // Front-North-West
    this->fields_bufS[FNW] = ZeltronArray3D<double>("fields_bufSFNW", 2, 2, 2);
    this->fields_bufR[FNW] = ZeltronArray3D<double>("fields_bufRFNW", 2, 2, 2);

    // Allocate the MPI buffers for the particles
    // Fixed size to increase performance (avoid dynamic allocation)
    // The default size is : "(1.0 + safety_factor) * PPC * Ncells * 8"
    int size_bufferX = static_cast<int>((1.0 + this->safety_factor) * params.PPC * this->size_x * 8);
    int size_bufferY = static_cast<int>((1.0 + this->safety_factor) * params.PPC * this->size_y * 8);
    int size_bufferZ = static_cast<int>((1.0 + this->safety_factor) * params.PPC * this->size_z * 8);
    int size_corners = static_cast<int>((1.0 + this->safety_factor) * params.PPC * 8);
    // FACES
    // Send
    this->particles_bufS[N]  = ZeltronArray1D<double>("particles_bufSN" , size_bufferX * size_bufferZ);
    this->particles_bufS[E]  = ZeltronArray1D<double>("particles_bufSE" , size_bufferY * size_bufferZ);
    this->particles_bufS[S]  = ZeltronArray1D<double>("particles_bufSS" , size_bufferX * size_bufferZ);
    this->particles_bufS[W]  = ZeltronArray1D<double>("particles_bufSW" , size_bufferY * size_bufferZ);
    this->particles_bufS[F]  = ZeltronArray1D<double>("particles_bufSF" , size_bufferX * size_bufferY);
    this->particles_bufS[B]  = ZeltronArray1D<double>("particles_bufSB" , size_bufferX * size_bufferY);
    // Receive
    this->particles_bufR[N]  = ZeltronArray1D<double>("particles_bufRN" , size_bufferX * size_bufferZ);
    this->particles_bufR[E]  = ZeltronArray1D<double>("particles_bufRE" , size_bufferY * size_bufferZ);
    this->particles_bufR[S]  = ZeltronArray1D<double>("particles_bufRS" , size_bufferX * size_bufferZ);
    this->particles_bufR[W]  = ZeltronArray1D<double>("particles_bufRW" , size_bufferY * size_bufferZ);
    this->particles_bufR[F]  = ZeltronArray1D<double>("particles_bufRF" , size_bufferX * size_bufferY);
    this->particles_bufR[B]  = ZeltronArray1D<double>("particles_bufRB" , size_bufferX * size_bufferY);
    // EDGES
    // Send
    this->particles_bufS[BN] = ZeltronArray1D<double>("particles_bufSBN", size_bufferX);
    this->particles_bufS[BE] = ZeltronArray1D<double>("particles_bufSBE", size_bufferY);
    this->particles_bufS[BS] = ZeltronArray1D<double>("particles_bufSBS", size_bufferX);
    this->particles_bufS[BW] = ZeltronArray1D<double>("particles_bufSBW", size_bufferY);
    this->particles_bufS[NE] = ZeltronArray1D<double>("particles_bufSNE", size_bufferZ);
    this->particles_bufS[SE] = ZeltronArray1D<double>("particles_bufSSE", size_bufferZ);
    this->particles_bufS[SW] = ZeltronArray1D<double>("particles_bufSSW", size_bufferZ);
    this->particles_bufS[NW] = ZeltronArray1D<double>("particles_bufSNW", size_bufferZ);
    this->particles_bufS[FN] = ZeltronArray1D<double>("particles_bufSFN", size_bufferX);
    this->particles_bufS[FE] = ZeltronArray1D<double>("particles_bufSFE", size_bufferY);
    this->particles_bufS[FS] = ZeltronArray1D<double>("particles_bufSFS", size_bufferX);
    this->particles_bufS[FW] = ZeltronArray1D<double>("particles_bufSFW", size_bufferY);
    // Receive
    this->particles_bufR[BN] = ZeltronArray1D<double>("particles_bufRBN", size_bufferX);
    this->particles_bufR[BE] = ZeltronArray1D<double>("particles_bufRBE", size_bufferY);
    this->particles_bufR[BS] = ZeltronArray1D<double>("particles_bufRBS", size_bufferX);
    this->particles_bufR[BW] = ZeltronArray1D<double>("particles_bufRBW", size_bufferY);
    this->particles_bufR[NE] = ZeltronArray1D<double>("particles_bufRNE", size_bufferZ);
    this->particles_bufR[SE] = ZeltronArray1D<double>("particles_bufRSE", size_bufferZ);
    this->particles_bufR[SW] = ZeltronArray1D<double>("particles_bufRSW", size_bufferZ);
    this->particles_bufR[NW] = ZeltronArray1D<double>("particles_bufRNW", size_bufferZ);
    this->particles_bufR[FN] = ZeltronArray1D<double>("particles_bufRFN", size_bufferX);
    this->particles_bufR[FE] = ZeltronArray1D<double>("particles_bufRFE", size_bufferY);
    this->particles_bufR[FS] = ZeltronArray1D<double>("particles_bufRFS", size_bufferX);
    this->particles_bufR[FW] = ZeltronArray1D<double>("particles_bufRFW", size_bufferY);
    // CORNERS
    // Send
    this->particles_bufS[BNE] = ZeltronArray1D<double>("particles_bufSBNE", size_corners);
    this->particles_bufS[BSE] = ZeltronArray1D<double>("particles_bufSBSE", size_corners);
    this->particles_bufS[BSW] = ZeltronArray1D<double>("particles_bufSBSW", size_corners);
    this->particles_bufS[BNW] = ZeltronArray1D<double>("particles_bufSBNW", size_corners);
    this->particles_bufS[FNE] = ZeltronArray1D<double>("particles_bufSFNE", size_corners);
    this->particles_bufS[FSE] = ZeltronArray1D<double>("particles_bufSFSE", size_corners);
    this->particles_bufS[FSW] = ZeltronArray1D<double>("particles_bufSFSW", size_corners);
    this->particles_bufS[FNW] = ZeltronArray1D<double>("particles_bufSFNW", size_corners);
    // Receive
    this->particles_bufR[BNE] = ZeltronArray1D<double>("particles_bufRBNE", size_corners);
    this->particles_bufR[BSE] = ZeltronArray1D<double>("particles_bufRBSE", size_corners);
    this->particles_bufR[BSW] = ZeltronArray1D<double>("particles_bufRBSW", size_corners);
    this->particles_bufR[BNW] = ZeltronArray1D<double>("particles_bufRBNW", size_corners);
    this->particles_bufR[FNE] = ZeltronArray1D<double>("particles_bufRFNE", size_corners);
    this->particles_bufR[FSE] = ZeltronArray1D<double>("particles_bufRFSE", size_corners);
    this->particles_bufR[FSW] = ZeltronArray1D<double>("particles_bufRFSW", size_corners);
    this->particles_bufR[FNW] = ZeltronArray1D<double>("particles_bufRFNW", size_corners);

    #endif

}

#ifdef WITH_MPI

//************************************************************************************//
// Initialize MPI topology for domain decomposition
//
//         -BACK-             -CENTER-             -FRONT-
//
//    BNW----BN----BNE      NW----N-----NE     FNW----FN----FNE
//     |     |      |       |     |     |       |     |      |
//    BW-----B------BE      W---prank---E      FW-----F------FE
//     |     |      |       |     |     |       |     |      |
//    BSW----BS----BSE      SW----S-----SE     FSW----FS----FSE
//
// Or in terms of indices
//
//      7-----0-----4      16----9-----13     24----17-----21
//      |     |     |       |    |     |       |     |     |
//      3-----8-----1      12--prank---10     20----25-----18
//      |     |     |       |    |     |       |     |     |
//      6-----2-----5      15----11----14     23----19-----22
//
//************************************************************************************//
void Mpi3D::topology()
{

    // MPI topology dimension
    int dims[3] = {params.NPX, params.NPY, params.NPZ};

    // MPI topology periods
    int periods[3] = {1, 1, 1}; // Periodic in all directions

    // MPI topology reordering
    int reorder = 0; // No reordering

    // Synchronize CUDA operations before each MPI call
    Kokkos::fence();
    
    // Creation of the dimension in each direction
    MPI_Dims_create(psize, 3, dims);

    // Creation of the cartesian communicator
    MPI_Cart_create(MPI_COMM_WORLD, 3, dims, periods, reorder, &comm);

    // Get the coordinates of the MPI rank
    MPI_Cart_coords(comm, prank, 3, coords);

    // Get the neighbors of the MPI rank

    int BNorth  = 0, BEast  = 1, BSouth = 2, BWest  = 3;
    int BNEast  = 4, BSEast = 5, BSWest = 6, BNWest = 7;
    int BCenter = 8;

    int North = 9,  East  = 10, South = 11, West  = 12;
    int NEast = 13, SEast = 14, SWest = 15, NWest = 16;

    int FNorth  = 17, FEast  = 18, FSouth = 19, FWest  = 20;
    int FNEast  = 21, FSEast = 22, FSWest = 23, FNWest = 24;
    int FCenter = 25;
    
    // West-East neighbors
    MPI_Cart_shift(comm, 0, 1, &neighbors[West], &neighbors[East]);
    
    // North-South neighbors
    MPI_Cart_shift(comm, 1, 1, &neighbors[South], &neighbors[North]);

    // Front-Back neighbors
    MPI_Cart_shift(comm, 2, 1, &neighbors[BCenter], &neighbors[FCenter]);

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

    // Back-North
    MPI_Sendrecv(&neighbors[North], 1, MPI_INT, neighbors[FCenter], 1, &neighbors[BNorth], 1, MPI_INT, neighbors[BCenter], 1, comm, &status);

    // Back-South
    MPI_Sendrecv(&neighbors[South], 1, MPI_INT, neighbors[FCenter], 1, &neighbors[BSouth], 1, MPI_INT, neighbors[BCenter], 1, comm, &status);

    // Back-East
    MPI_Sendrecv(&neighbors[East], 1, MPI_INT, neighbors[FCenter], 1, &neighbors[BEast], 1, MPI_INT, neighbors[BCenter], 1, comm, &status);

    // Back-West
    MPI_Sendrecv(&neighbors[West], 1, MPI_INT, neighbors[FCenter], 1, &neighbors[BWest], 1, MPI_INT, neighbors[BCenter], 1, comm, &status);

    // Front-North
    MPI_Sendrecv(&neighbors[North], 1, MPI_INT, neighbors[BCenter], 1, &neighbors[FNorth], 1, MPI_INT, neighbors[FCenter], 1, comm, &status);

    // Front-South
    MPI_Sendrecv(&neighbors[South], 1, MPI_INT, neighbors[BCenter], 1, &neighbors[FSouth], 1, MPI_INT, neighbors[FCenter], 1, comm, &status);

    // Front-East
    MPI_Sendrecv(&neighbors[East], 1, MPI_INT, neighbors[BCenter], 1, &neighbors[FEast], 1, MPI_INT, neighbors[FCenter], 1, comm, &status);

    // Front-West
    MPI_Sendrecv(&neighbors[West], 1, MPI_INT, neighbors[BCenter], 1, &neighbors[FWest], 1, MPI_INT, neighbors[FCenter], 1, comm, &status);

    // Back-NEast
    MPI_Sendrecv(&neighbors[NEast], 1, MPI_INT, neighbors[FCenter], 1, &neighbors[BNEast], 1, MPI_INT, neighbors[BCenter], 1, comm, &status);

    // Back-SEast
    MPI_Sendrecv(&neighbors[SEast], 1, MPI_INT, neighbors[FCenter], 1, &neighbors[BSEast], 1, MPI_INT, neighbors[BCenter], 1, comm, &status);

    // Back-SWest
    MPI_Sendrecv(&neighbors[SWest], 1, MPI_INT, neighbors[FCenter], 1, &neighbors[BSWest], 1, MPI_INT, neighbors[BCenter], 1, comm, &status);

    // Back-NWest
    MPI_Sendrecv(&neighbors[NWest], 1, MPI_INT, neighbors[FCenter], 1, &neighbors[BNWest], 1, MPI_INT, neighbors[BCenter], 1, comm, &status);

    // Front-NEast
    MPI_Sendrecv(&neighbors[NEast], 1, MPI_INT, neighbors[BCenter], 1, &neighbors[FNEast], 1, MPI_INT, neighbors[FCenter], 1, comm, &status);

    // Front-SEast
    MPI_Sendrecv(&neighbors[SEast], 1, MPI_INT, neighbors[BCenter], 1, &neighbors[FSEast], 1, MPI_INT, neighbors[FCenter], 1, comm, &status);

    // Front-SWest
    MPI_Sendrecv(&neighbors[SWest], 1, MPI_INT, neighbors[BCenter], 1, &neighbors[FSWest], 1, MPI_INT, neighbors[FCenter], 1, comm, &status);

    // Front-NWest
    MPI_Sendrecv(&neighbors[NWest], 1, MPI_INT, neighbors[BCenter], 1, &neighbors[FNWest], 1, MPI_INT, neighbors[FCenter], 1, comm, &status);

}

//************************************************************************************//
// Apply MPI communications for the fields
//************************************************************************************//
void Mpi3D::fields(ZeltronArray3D<double> &m_field)
{

    // Time stamp
    Kokkos::fence();
    double tfields = timer.seconds();

    // Load the number of grid cells per MPI process
    auto NCXp = this->NCXp;
    auto NCYp = this->NCYp;
    auto NCZp = this->NCZp;

    // Load the MPI buffers
    // FACES
    // send
    auto bufSN = this->fields_bufS[N];
    auto bufSE = this->fields_bufS[E];
    auto bufSS = this->fields_bufS[S];
    auto bufSW = this->fields_bufS[W];
    auto bufSF = this->fields_bufS[F];
    auto bufSB = this->fields_bufS[B];
    // receive
    auto bufRN = this->fields_bufR[N];
    auto bufRE = this->fields_bufR[E];
    auto bufRS = this->fields_bufR[S];
    auto bufRW = this->fields_bufR[W];
    auto bufRF = this->fields_bufR[F];
    auto bufRB = this->fields_bufR[B];

    // Load buffers with data to send
    // FACES
    zeltron_for("load_buffers_X", 1, NCYp+2, 1, NCZp+2, KOKKOS_LAMBDA(int j, int k) {
        bufSE(j, k, 0) = m_field(NCXp, j, k);
        bufSW(j, k, 0) = m_field(2   , j, k);
        bufSW(j, k, 1) = m_field(1   , j, k);
    });

    zeltron_for("load_buffers_Y", 1, NCXp+2, 1, NCZp+2, KOKKOS_LAMBDA(int i, int k) {
        bufSN(i, k, 0) = m_field(i, NCYp, k);
        bufSS(i, k, 0) = m_field(i, 2   , k);
        bufSS(i, k, 1) = m_field(i, 1   , k);
    });

    zeltron_for("load_buffers_Z", 1, NCXp+2, 1, NCYp+2, KOKKOS_LAMBDA(int i, int j) {
        bufSF(i, j, 0) = m_field(i, j, NCZp);
        bufSB(i, j, 0) = m_field(i, j, 2   );
        bufSB(i, j, 1) = m_field(i, j, 1   );
    });

    // Synchronize before each MPI call
    Kokkos::fence();

    MPI_Status status;

    // Send and receive data at the boundaries of the MPI domain
    // FACES
    MPI_Sendrecv(bufSN.data(), bufSN.size(), MPI_DOUBLE, neighbors[9] , 1, bufRS.data(), bufRS.size(), MPI_DOUBLE, neighbors[11], 1, comm, &status);
    MPI_Sendrecv(bufSE.data(), bufSE.size(), MPI_DOUBLE, neighbors[10], 2, bufRW.data(), bufRW.size(), MPI_DOUBLE, neighbors[12], 2, comm, &status);
    MPI_Sendrecv(bufSS.data(), bufSS.size(), MPI_DOUBLE, neighbors[11], 3, bufRN.data(), bufRN.size(), MPI_DOUBLE, neighbors[9] , 3, comm, &status);
    MPI_Sendrecv(bufSW.data(), bufSW.size(), MPI_DOUBLE, neighbors[12], 4, bufRE.data(), bufRE.size(), MPI_DOUBLE, neighbors[10], 4, comm, &status);
    MPI_Sendrecv(bufSF.data(), bufSF.size(), MPI_DOUBLE, neighbors[25], 5, bufRB.data(), bufRB.size(), MPI_DOUBLE, neighbors[8] , 5, comm, &status);
    MPI_Sendrecv(bufSB.data(), bufSB.size(), MPI_DOUBLE, neighbors[8] , 6, bufRF.data(), bufRF.size(), MPI_DOUBLE, neighbors[25], 6, comm, &status);

    // Update the boundary values
    // FACES
    zeltron_for("update_boundaries_X", 1, NCYp+2, 1, NCZp+2, KOKKOS_LAMBDA(int j, int k) {
        m_field(0     , j, k) = bufRW(j, k, 0);
        m_field(NCXp+2, j, k) = bufRE(j, k, 0);
        m_field(NCXp+1, j, k) = bufRE(j, k, 1);
    });

    zeltron_for("update_boundaries_Y", 1, NCXp+2, 1, NCZp+2, KOKKOS_LAMBDA(int i, int k) {
        m_field(i, 0     , k) = bufRS(i, k, 0);
        m_field(i, NCYp+2, k) = bufRN(i, k, 0);
        m_field(i, NCYp+1, k) = bufRN(i, k, 1);
    });

    zeltron_for("update_boundaries_Z", 1, NCXp+2, 1, NCYp+2, KOKKOS_LAMBDA(int i, int j) {
        m_field(i, j, 0     ) = bufRB(i, j, 0);
        m_field(i, j, NCZp+2) = bufRF(i, j, 0);
        m_field(i, j, NCZp+1) = bufRF(i, j, 1);
    });

    // Measure duration of the fields MPI communications
    Kokkos::fence();
    this->time_fields += timer.seconds() - tfields;

}

//************************************************************************************//
// Apply MPI communications for the currents
//************************************************************************************//
void Mpi3D::currents(ZeltronArray3D<double> &m_current)
{

    // Time stamp
    Kokkos::fence();
    double tcurrents = timer.seconds();

    // Load the number of grid cells per MPI process
    auto NCXp = this->NCXp;
    auto NCYp = this->NCYp;
    auto NCZp = this->NCZp;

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
    auto bufSF = this->fields_bufS[F];
    auto bufRF = this->fields_bufR[F];
    auto bufSB = this->fields_bufS[B];
    auto bufRB = this->fields_bufR[B];

    // EDGES
    // send
    auto bufSBN = this->fields_bufS[BN];
    auto bufSBE = this->fields_bufS[BE];
    auto bufSBS = this->fields_bufS[BS];
    auto bufSBW = this->fields_bufS[BW];
    auto bufSNE = this->fields_bufS[NE];
    auto bufSSE = this->fields_bufS[SE];
    auto bufSSW = this->fields_bufS[SW];
    auto bufSNW = this->fields_bufS[NW];
    auto bufSFN = this->fields_bufS[FN];
    auto bufSFE = this->fields_bufS[FE];
    auto bufSFS = this->fields_bufS[FS];
    auto bufSFW = this->fields_bufS[FW];
    // receive
    auto bufRBN = this->fields_bufR[BN];
    auto bufRBE = this->fields_bufR[BE];
    auto bufRBS = this->fields_bufR[BS];
    auto bufRBW = this->fields_bufR[BW];
    auto bufRNE = this->fields_bufR[NE];
    auto bufRSE = this->fields_bufR[SE];
    auto bufRSW = this->fields_bufR[SW];
    auto bufRNW = this->fields_bufR[NW];
    auto bufRFN = this->fields_bufR[FN];
    auto bufRFE = this->fields_bufR[FE];
    auto bufRFS = this->fields_bufR[FS];
    auto bufRFW = this->fields_bufR[FW];

    // CORNERS
    auto bufSBNE = this->fields_bufS[BNE];
    auto bufSBNW = this->fields_bufS[BNW];
    auto bufSBSE = this->fields_bufS[BSE];
    auto bufSBSW = this->fields_bufS[BSW];
    auto bufSFNE = this->fields_bufS[FNE];
    auto bufSFNW = this->fields_bufS[FNW];
    auto bufSFSE = this->fields_bufS[FSE];
    auto bufSFSW = this->fields_bufS[FSW];

    auto bufRBNE = this->fields_bufR[BNE];
    auto bufRBNW = this->fields_bufR[BNW];
    auto bufRBSE = this->fields_bufR[BSE];
    auto bufRBSW = this->fields_bufR[BSW];
    auto bufRFNE = this->fields_bufR[FNE];
    auto bufRFNW = this->fields_bufR[FNW];
    auto bufRFSE = this->fields_bufR[FSE];
    auto bufRFSW = this->fields_bufR[FSW];

    // Load buffers with data to send
    // FACES
    zeltron_for("load_current_buffers_X", 1, NCYp+2, 1, NCZp+2, KOKKOS_LAMBDA(int j, int k) {
        bufSE(j ,k ,0) = m_current(NCXp+1, j, k);
        bufSE(j ,k ,1) = m_current(NCXp+2, j, k);

        bufSW(j, k, 0) = m_current(0, j, k);
        bufSW(j, k, 1) = m_current(1, j, k);
    });

    zeltron_for("load_current_buffers_Y", 1, NCXp+2, 1, NCZp+2, KOKKOS_LAMBDA(int i, int k) {
        bufSN(i, k, 0) = m_current(i, NCYp+1, k);
        bufSN(i, k, 1) = m_current(i, NCYp+2, k);

        bufSS(i, k, 0) = m_current(i, 0, k);
        bufSS(i, k, 1) = m_current(i, 1, k);
    });

    zeltron_for("load_current_buffers_Z", 1, NCXp+2, 1, NCYp+2, KOKKOS_LAMBDA(int i, int j) {
        bufSF(i, j, 0) = m_current(i, j, NCZp+1);
        bufSF(i, j, 1) = m_current(i, j, NCZp+2);

        bufSB(i, j, 0) = m_current(i, j, 0);
        bufSB(i, j, 1) = m_current(i, j, 1);
    });

    // EDGES
    zeltron_for("load_current_buffers_edges_YZ", 1, NCXp+2, KOKKOS_LAMBDA(int i) {
        bufSBN(i, 0, 0) = m_current(i, NCYp+1, 0);
        bufSBN(i, 0, 1) = m_current(i, NCYp+1, 1);
        bufSBN(i, 1, 0) = m_current(i, NCYp+2, 0);
        bufSBN(i, 1, 1) = m_current(i, NCYp+2, 1);

        bufSBS(i, 0, 0) = m_current(i, 0, 0);
        bufSBS(i, 0, 1) = m_current(i, 0, 1);
        bufSBS(i, 1, 0) = m_current(i, 1, 0);
        bufSBS(i, 1, 1) = m_current(i, 1, 1);

        bufSFN(i, 0, 0) = m_current(i, NCYp+1, NCZp+1);
        bufSFN(i, 0, 1) = m_current(i, NCYp+1, NCZp+2);
        bufSFN(i, 1, 0) = m_current(i, NCYp+2, NCZp+1);
        bufSFN(i, 1, 1) = m_current(i, NCYp+2, NCZp+2);

        bufSFS(i, 0, 0) = m_current(i, 0, NCZp+1);
        bufSFS(i, 0, 1) = m_current(i, 0, NCZp+2);
        bufSFS(i, 1, 0) = m_current(i, 1, NCZp+1);
        bufSFS(i, 1, 1) = m_current(i, 1, NCZp+2);
    });

    zeltron_for("load_current_buffers_edges_XZ", 1, NCYp+2, KOKKOS_LAMBDA(int j) {
        bufSBE(j, 0, 0) = m_current(NCXp+1, j, 0);
        bufSBE(j, 0, 1) = m_current(NCXp+1, j, 1);
        bufSBE(j, 1, 0) = m_current(NCXp+2, j, 0);
        bufSBE(j, 1, 1) = m_current(NCXp+2, j, 1);

        bufSBW(j, 0, 0) = m_current(0, j, 0);
        bufSBW(j, 0, 1) = m_current(0, j, 1);
        bufSBW(j, 1, 0) = m_current(1, j, 0);
        bufSBW(j, 1, 1) = m_current(1, j, 1);

        bufSFE(j, 0, 0) = m_current(NCXp+1, j, NCZp+1);
        bufSFE(j, 0, 1) = m_current(NCXp+1, j, NCZp+2);
        bufSFE(j, 1, 0) = m_current(NCXp+2, j, NCZp+1);
        bufSFE(j, 1, 1) = m_current(NCXp+2, j, NCZp+2);

        bufSFW(j, 0, 0) = m_current(0, j, NCZp+1);
        bufSFW(j, 0, 1) = m_current(0, j, NCZp+2);
        bufSFW(j, 1, 0) = m_current(1, j, NCZp+1);
        bufSFW(j, 1, 1) = m_current(1, j, NCZp+2);
    });

    zeltron_for("load_current_buffers_edges_XY", 1, NCZp+2, KOKKOS_LAMBDA(int k) {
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

    // CORNERS
    zeltron_for("load_current_corners", 0, 2, 0, 2, 0, 2, KOKKOS_LAMBDA(int i, int j, int k) {
        bufSBNE(i, j, k) = m_current(NCXp+i+1, NCYp+j+1, k       );
        bufSBSE(i, j, k) = m_current(NCXp+i+1, j       , k       );
        bufSBSW(i, j, k) = m_current(i       , j       , k       );
        bufSBNW(i, j, k) = m_current(i       , NCYp+j+1, k       );
        bufSFNE(i, j, k) = m_current(NCXp+i+1, NCYp+j+1, NCZp+k+1);
        bufSFSE(i, j, k) = m_current(NCXp+i+1, j       , NCZp+k+1);
        bufSFSW(i, j, k) = m_current(i       , j       , NCZp+k+1);
        bufSFNW(i, j, k) = m_current(i       , NCYp+j+1, NCZp+k+1);
    });

    // Synchronize before each MPI call
    Kokkos::fence();

    MPI_Status status;

    // Send and receive data at the boundaries of the MPI domain
    // FACES
    MPI_Sendrecv(bufSN.data(), bufSN.size(), MPI_DOUBLE, neighbors[9] , 1, bufRS.data(), bufRS.size(), MPI_DOUBLE, neighbors[11], 1, comm, &status);
    MPI_Sendrecv(bufSE.data(), bufSE.size(), MPI_DOUBLE, neighbors[10], 2, bufRW.data(), bufRW.size(), MPI_DOUBLE, neighbors[12], 2, comm, &status);
    MPI_Sendrecv(bufSS.data(), bufSS.size(), MPI_DOUBLE, neighbors[11], 3, bufRN.data(), bufRN.size(), MPI_DOUBLE, neighbors[9] , 3, comm, &status);
    MPI_Sendrecv(bufSW.data(), bufSW.size(), MPI_DOUBLE, neighbors[12], 4, bufRE.data(), bufRE.size(), MPI_DOUBLE, neighbors[10], 4, comm, &status);
    MPI_Sendrecv(bufSF.data(), bufSF.size(), MPI_DOUBLE, neighbors[25], 5, bufRB.data(), bufRB.size(), MPI_DOUBLE, neighbors[8] , 5, comm, &status);
    MPI_Sendrecv(bufSB.data(), bufSB.size(), MPI_DOUBLE, neighbors[8] , 6, bufRF.data(), bufRF.size(), MPI_DOUBLE, neighbors[25], 6, comm, &status);
    // EDGES
    MPI_Sendrecv(bufSBN.data(), bufSBN.size(), MPI_DOUBLE, neighbors[0] , 7 , bufRFS.data(), bufRFS.size(), MPI_DOUBLE, neighbors[19], 7 , comm, &status);
    MPI_Sendrecv(bufSBE.data(), bufSBE.size(), MPI_DOUBLE, neighbors[1] , 8 , bufRFW.data(), bufRFW.size(), MPI_DOUBLE, neighbors[20], 8 , comm, &status);
    MPI_Sendrecv(bufSBS.data(), bufSBS.size(), MPI_DOUBLE, neighbors[2] , 9 , bufRFN.data(), bufRFN.size(), MPI_DOUBLE, neighbors[17], 9 , comm, &status);
    MPI_Sendrecv(bufSBW.data(), bufSBW.size(), MPI_DOUBLE, neighbors[3] , 10, bufRFE.data(), bufRFE.size(), MPI_DOUBLE, neighbors[18], 10, comm, &status);
    MPI_Sendrecv(bufSNE.data(), bufSNE.size(), MPI_DOUBLE, neighbors[13], 11, bufRSW.data(), bufRSW.size(), MPI_DOUBLE, neighbors[15], 11, comm, &status);
    MPI_Sendrecv(bufSSE.data(), bufSSE.size(), MPI_DOUBLE, neighbors[14], 12, bufRNW.data(), bufRNW.size(), MPI_DOUBLE, neighbors[16], 12, comm, &status);
    MPI_Sendrecv(bufSSW.data(), bufSSW.size(), MPI_DOUBLE, neighbors[15], 13, bufRNE.data(), bufRNE.size(), MPI_DOUBLE, neighbors[13], 13, comm, &status);
    MPI_Sendrecv(bufSNW.data(), bufSNW.size(), MPI_DOUBLE, neighbors[16], 14, bufRSE.data(), bufRSE.size(), MPI_DOUBLE, neighbors[14], 14, comm, &status);
    MPI_Sendrecv(bufSFN.data(), bufSFN.size(), MPI_DOUBLE, neighbors[17], 15, bufRBS.data(), bufRBS.size(), MPI_DOUBLE, neighbors[2] , 15, comm, &status);
    MPI_Sendrecv(bufSFE.data(), bufSFE.size(), MPI_DOUBLE, neighbors[18], 16, bufRBW.data(), bufRBW.size(), MPI_DOUBLE, neighbors[3] , 16, comm, &status);
    MPI_Sendrecv(bufSFS.data(), bufSFS.size(), MPI_DOUBLE, neighbors[19], 17, bufRBN.data(), bufRBN.size(), MPI_DOUBLE, neighbors[0] , 17, comm, &status);
    MPI_Sendrecv(bufSFW.data(), bufSFW.size(), MPI_DOUBLE, neighbors[20], 18, bufRBE.data(), bufRBE.size(), MPI_DOUBLE, neighbors[1] , 18, comm, &status);
    // CORNERS
    MPI_Sendrecv(bufSBNE.data(), bufSBNE.size(), MPI_DOUBLE, neighbors[4] , 19, bufRFSW.data(), bufRFSW.size(), MPI_DOUBLE, neighbors[23], 19, comm, &status);
    MPI_Sendrecv(bufSBNW.data(), bufSBNW.size(), MPI_DOUBLE, neighbors[7] , 20, bufRFSE.data(), bufRFSE.size(), MPI_DOUBLE, neighbors[22], 20, comm, &status);
    MPI_Sendrecv(bufSBSE.data(), bufSBSE.size(), MPI_DOUBLE, neighbors[5] , 21, bufRFNW.data(), bufRFNW.size(), MPI_DOUBLE, neighbors[24], 21, comm, &status);
    MPI_Sendrecv(bufSBSW.data(), bufSBSW.size(), MPI_DOUBLE, neighbors[6] , 22, bufRFNE.data(), bufRFNE.size(), MPI_DOUBLE, neighbors[21], 22, comm, &status);
    MPI_Sendrecv(bufSFNE.data(), bufSFNE.size(), MPI_DOUBLE, neighbors[21], 23, bufRBSW.data(), bufRBSW.size(), MPI_DOUBLE, neighbors[6] , 23, comm, &status);
    MPI_Sendrecv(bufSFNW.data(), bufSFNW.size(), MPI_DOUBLE, neighbors[24], 24, bufRBSE.data(), bufRBSE.size(), MPI_DOUBLE, neighbors[5] , 24, comm, &status);
    MPI_Sendrecv(bufSFSE.data(), bufSFSE.size(), MPI_DOUBLE, neighbors[22], 25, bufRBNW.data(), bufRBNW.size(), MPI_DOUBLE, neighbors[7] , 25, comm, &status);
    MPI_Sendrecv(bufSFSW.data(), bufSFSW.size(), MPI_DOUBLE, neighbors[23], 26, bufRBNE.data(), bufRBNE.size(), MPI_DOUBLE, neighbors[4] , 26, comm, &status);

    // Update the boundary values
    // FACES
    zeltron_for("update_current_boundaries_X", 1, NCYp+2, 1, NCZp+2, KOKKOS_LAMBDA(int j, int k) {
        m_current(1, j, k)      += bufRW(j, k, 0);
        m_current(2, j, k)      += bufRW(j, k, 1);

        m_current(NCXp  , j, k) += bufRE(j, k, 0);
        m_current(NCXp+1, j, k) += bufRE(j, k, 1);
    });

    zeltron_for("update_current_boundaries_Y", 1, NCXp+2, 1, NCZp+2, KOKKOS_LAMBDA(int i, int k) {
        m_current(i, 1, k)      += bufRS(i, k, 0);
        m_current(i, 2, k)      += bufRS(i, k, 1);

        m_current(i, NCYp  , k) += bufRN(i, k, 0);
        m_current(i, NCYp+1, k) += bufRN(i, k, 1);
    });

    zeltron_for("update_current_boundaries_Z", 1, NCXp+2, 1, NCYp+2, KOKKOS_LAMBDA(int i, int j) {
        m_current(i, j, 1)      += bufRB(i, j, 0);
        m_current(i, j, 2)      += bufRB(i, j, 1);

        m_current(i, j, NCZp)   += bufRF(i, j, 0);
        m_current(i, j, NCZp+1) += bufRF(i, j, 1);
    });

    // EDGES
    zeltron_for("update_current_edges_X", 1, NCXp+2, KOKKOS_LAMBDA(int i) {

        m_current(i, NCYp  , 1)      += bufRBN(i, 0, 0);
        m_current(i, NCYp  , 2)      += bufRBN(i, 0, 1);
        m_current(i, NCYp+1, 1)      += bufRBN(i, 1, 0);
        m_current(i, NCYp+1, 2)      += bufRBN(i, 1, 1);

        m_current(i, 1, 1)           += bufRBS(i, 0, 0);
        m_current(i, 1, 2)           += bufRBS(i, 0, 1);
        m_current(i, 2, 1)           += bufRBS(i, 1, 0);
        m_current(i, 2, 2)           += bufRBS(i, 1, 1);

        m_current(i, NCYp  , NCZp  ) += bufRFN(i, 0, 0);
        m_current(i, NCYp  , NCZp+1) += bufRFN(i, 0, 1);
        m_current(i, NCYp+1, NCZp  ) += bufRFN(i, 1, 0);
        m_current(i, NCYp+1, NCZp+1) += bufRFN(i, 1, 1);

        m_current(i, 1, NCZp  )      += bufRFS(i, 0, 0);
        m_current(i, 1, NCZp+1)      += bufRFS(i, 0, 1);
        m_current(i, 2, NCZp  )      += bufRFS(i, 1, 0);
        m_current(i, 2, NCZp+1)      += bufRFS(i, 1, 1);

    });

    zeltron_for("update_current_edges_Y", 1, NCYp+2, KOKKOS_LAMBDA(int j) {

        m_current(NCXp  , j, 1)      += bufRBE(j, 0, 0);
        m_current(NCXp  , j, 2)      += bufRBE(j, 0, 1);
        m_current(NCXp+1, j, 1)      += bufRBE(j, 1, 0);
        m_current(NCXp+1, j, 2)      += bufRBE(j, 1, 1);

        m_current(1, j, 1)           += bufRBW(j, 0, 0);
        m_current(1, j, 2)           += bufRBW(j, 0, 1);
        m_current(2, j, 1)           += bufRBW(j, 1, 0);
        m_current(2, j, 2)           += bufRBW(j, 1, 1);

        m_current(NCXp  , j, NCZp  ) += bufRFE(j, 0, 0);
        m_current(NCXp  , j, NCZp+1) += bufRFE(j, 0, 1);
        m_current(NCXp+1, j, NCZp  ) += bufRFE(j, 1, 0);
        m_current(NCXp+1, j, NCZp+1) += bufRFE(j, 1, 1);

        m_current(1, j, NCZp  )      += bufRFW(j, 0, 0);
        m_current(1, j, NCZp+1)      += bufRFW(j, 0, 1);
        m_current(2, j, NCZp  )      += bufRFW(j, 1, 0);
        m_current(2, j, NCZp+1)      += bufRFW(j, 1, 1);

    });

    zeltron_for("update_current_edges_Z", 1, NCZp+2, KOKKOS_LAMBDA(int k) {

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

    // CORNERS
    zeltron_for("update_current_corners", 0, 2, 0, 2, 0, 2, KOKKOS_LAMBDA(int i, int j, int k) {
        m_current(i+1   , j+1   , k+1)    += bufRBSW(i, j, k);
        m_current(i+1   , j+1   , k+NCZp) += bufRFSW(i, j, k);
        m_current(i+1   , j+NCYp, k+1)    += bufRBNW(i, j, k);
        m_current(i+1   , j+NCYp, k+NCZp) += bufRFNW(i, j, k);
        m_current(i+NCXp, j+1   , k+1)    += bufRBSE(i, j, k);
        m_current(i+NCXp, j+1   , k+NCZp) += bufRFSE(i, j, k);
        m_current(i+NCXp, j+NCYp, k+1)    += bufRBNE(i, j, k);
        m_current(i+NCXp, j+NCYp, k+NCZp) += bufRFNE(i, j, k);
    });

    // Measure duration of the currents MPI communications
    Kokkos::fence();
    this->time_currents += timer.seconds() - tcurrents;

}

//************************************************************************************//
// Apply MPI communications for the particles
//************************************************************************************//
void Mpi3D::particles(Particles *my_particles, const Grid *my_grid)
{

    // Time stamp
    Kokkos::fence();
    double tparticles = timer.seconds();

    // Copy the parameters on the device
    auto dparams = params;

    // Load the number of grid cells per MPI process
    auto NCXp = this->NCXp;
    auto NCYp = this->NCYp;
    auto NCZp = this->NCZp;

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

    // BACK
    MPI_Sendrecv(Nparticle_out_host.data() + 0, 1, MPI_INT, neighbors[0], 0, Nparticle_in_host.data() + 19, 1, MPI_INT, neighbors[19], 0, comm, &status);
    MPI_Sendrecv(Nparticle_out_host.data() + 1, 1, MPI_INT, neighbors[1], 1, Nparticle_in_host.data() + 20, 1, MPI_INT, neighbors[20], 1, comm, &status);
    MPI_Sendrecv(Nparticle_out_host.data() + 2, 1, MPI_INT, neighbors[2], 2, Nparticle_in_host.data() + 17, 1, MPI_INT, neighbors[17], 2, comm, &status);
    MPI_Sendrecv(Nparticle_out_host.data() + 3, 1, MPI_INT, neighbors[3], 3, Nparticle_in_host.data() + 18, 1, MPI_INT, neighbors[18], 3, comm, &status);
    MPI_Sendrecv(Nparticle_out_host.data() + 4, 1, MPI_INT, neighbors[4], 4, Nparticle_in_host.data() + 23, 1, MPI_INT, neighbors[23], 4, comm, &status);
    MPI_Sendrecv(Nparticle_out_host.data() + 5, 1, MPI_INT, neighbors[5], 5, Nparticle_in_host.data() + 24, 1, MPI_INT, neighbors[24], 5, comm, &status);
    MPI_Sendrecv(Nparticle_out_host.data() + 6, 1, MPI_INT, neighbors[6], 6, Nparticle_in_host.data() + 21, 1, MPI_INT, neighbors[21], 6, comm, &status);
    MPI_Sendrecv(Nparticle_out_host.data() + 7, 1, MPI_INT, neighbors[7], 7, Nparticle_in_host.data() + 22, 1, MPI_INT, neighbors[22], 7, comm, &status);
    MPI_Sendrecv(Nparticle_out_host.data() + 8, 1, MPI_INT, neighbors[8], 8, Nparticle_in_host.data() + 25, 1, MPI_INT, neighbors[25], 8, comm, &status);
    // FRONT
    MPI_Sendrecv(Nparticle_out_host.data() + 9 , 1, MPI_INT, neighbors[9] , 9 , Nparticle_in_host.data() + 11, 1, MPI_INT, neighbors[11], 9 , comm, &status);
    MPI_Sendrecv(Nparticle_out_host.data() + 10, 1, MPI_INT, neighbors[10], 10, Nparticle_in_host.data() + 12, 1, MPI_INT, neighbors[12], 10, comm, &status);
    MPI_Sendrecv(Nparticle_out_host.data() + 11, 1, MPI_INT, neighbors[11], 11, Nparticle_in_host.data() + 9 , 1, MPI_INT, neighbors[9] , 11, comm, &status);
    MPI_Sendrecv(Nparticle_out_host.data() + 12, 1, MPI_INT, neighbors[12], 12, Nparticle_in_host.data() + 10, 1, MPI_INT, neighbors[10], 12, comm, &status);
    MPI_Sendrecv(Nparticle_out_host.data() + 13, 1, MPI_INT, neighbors[13], 13, Nparticle_in_host.data() + 15, 1, MPI_INT, neighbors[15], 13, comm, &status);
    MPI_Sendrecv(Nparticle_out_host.data() + 14, 1, MPI_INT, neighbors[14], 14, Nparticle_in_host.data() + 16, 1, MPI_INT, neighbors[16], 14, comm, &status);
    MPI_Sendrecv(Nparticle_out_host.data() + 15, 1, MPI_INT, neighbors[15], 15, Nparticle_in_host.data() + 13, 1, MPI_INT, neighbors[13], 15, comm, &status);
    MPI_Sendrecv(Nparticle_out_host.data() + 16, 1, MPI_INT, neighbors[16], 16, Nparticle_in_host.data() + 14, 1, MPI_INT, neighbors[14], 16, comm, &status);
    // FRONT
    MPI_Sendrecv(Nparticle_out_host.data() + 17, 1, MPI_INT, neighbors[17], 17, Nparticle_in_host.data() + 2 , 1, MPI_INT, neighbors[2] , 17, comm, &status);
    MPI_Sendrecv(Nparticle_out_host.data() + 18, 1, MPI_INT, neighbors[18], 18, Nparticle_in_host.data() + 3 , 1, MPI_INT, neighbors[3] , 18, comm, &status);
    MPI_Sendrecv(Nparticle_out_host.data() + 19, 1, MPI_INT, neighbors[19], 19, Nparticle_in_host.data() + 0 , 1, MPI_INT, neighbors[0] , 19, comm, &status);
    MPI_Sendrecv(Nparticle_out_host.data() + 20, 1, MPI_INT, neighbors[20], 20, Nparticle_in_host.data() + 1 , 1, MPI_INT, neighbors[1] , 20, comm, &status);
    MPI_Sendrecv(Nparticle_out_host.data() + 21, 1, MPI_INT, neighbors[21], 21, Nparticle_in_host.data() + 6 , 1, MPI_INT, neighbors[6] , 21, comm, &status);
    MPI_Sendrecv(Nparticle_out_host.data() + 22, 1, MPI_INT, neighbors[22], 22, Nparticle_in_host.data() + 7 , 1, MPI_INT, neighbors[7] , 22, comm, &status);
    MPI_Sendrecv(Nparticle_out_host.data() + 23, 1, MPI_INT, neighbors[23], 23, Nparticle_in_host.data() + 4 , 1, MPI_INT, neighbors[4] , 23, comm, &status);
    MPI_Sendrecv(Nparticle_out_host.data() + 24, 1, MPI_INT, neighbors[24], 24, Nparticle_in_host.data() + 5 , 1, MPI_INT, neighbors[5] , 24, comm, &status);
    MPI_Sendrecv(Nparticle_out_host.data() + 25, 1, MPI_INT, neighbors[25], 25, Nparticle_in_host.data() + 8 , 1, MPI_INT, neighbors[8] , 25, comm, &status);

    // Update the total number of particles per process
    int m_NP_new = m_NP;

    for (int i=0; i<26; i++)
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
    for (int i = 0; i < 26; ++i) {
        this->check_resize_buffers(Nparticle_out_host(i), this->particles_bufS[i]);
    }

    // RECEIVED
    for (int i = 0; i < 26; ++i) {
        this->check_resize_buffers(Nparticle_in_host(i), this->particles_bufR[i]);
    }

    //--------------------------------------------------------------------------------//

    // Call the sending buffers
    auto bufSBN  = this->particles_bufS[BN];
    auto bufSBE  = this->particles_bufS[BE];
    auto bufSBS  = this->particles_bufS[BS];
    auto bufSBW  = this->particles_bufS[BW];
    auto bufSBNE = this->particles_bufS[BNE];
    auto bufSBSE = this->particles_bufS[BSE];
    auto bufSBSW = this->particles_bufS[BSW];
    auto bufSBNW = this->particles_bufS[BNW];
    auto bufSB   = this->particles_bufS[B];
    auto bufSN   = this->particles_bufS[N];
    auto bufSE   = this->particles_bufS[E];
    auto bufSS   = this->particles_bufS[S];
    auto bufSW   = this->particles_bufS[W];
    auto bufSNE  = this->particles_bufS[NE];
    auto bufSSE  = this->particles_bufS[SE];
    auto bufSSW  = this->particles_bufS[SW];
    auto bufSNW  = this->particles_bufS[NW];
    auto bufSFN  = this->particles_bufS[FN];
    auto bufSFE  = this->particles_bufS[FE];
    auto bufSFS  = this->particles_bufS[FS];
    auto bufSFW  = this->particles_bufS[FW];
    auto bufSFNE = this->particles_bufS[FNE];
    auto bufSFSE = this->particles_bufS[FSE];
    auto bufSFSW = this->particles_bufS[FSW];
    auto bufSFNW = this->particles_bufS[FNW];
    auto bufSF   = this->particles_bufS[F];

    // Collect all sending buffers into an array
    ZeltronArray1D<double> all_send_buffers[] = {bufSBN, bufSBE, bufSBS, bufSBW, bufSBNE, bufSBSE, bufSBSW, bufSBNW, bufSB,
                                                 bufSN , bufSE , bufSS , bufSW , bufSNE , bufSSE , bufSSW , bufSNW ,
                                                 bufSFN, bufSFE, bufSFS, bufSFW, bufSFNE, bufSFSE, bufSFSW, bufSFNW, bufSF};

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
        auto zminp = zgp(1);
        auto zmaxp = zgp(NCZp + 1);

        // Check all directions
        int where_is_xp = (xp < xminp) ? 0 : (xp > xmaxp) ? 2 : 1;
        int where_is_yp = (yp < yminp) ? 0 : (yp > ymaxp) ? 2 : 1;
        int where_is_zp = (zp < zminp) ? 0 : (zp > zmaxp) ? 2 : 1;

        // Encode the particle position into a single and unique index
        int position_index = where_is_xp + 3 * where_is_yp + 9 * where_is_zp;

        // Remap onto the MPI topology
        int buffer_index = remap_neighbor_index(position_index);

        if (buffer_index == -1) // The particle remains in the subdomain
        {
            int index_remain = Kokkos::atomic_fetch_add(&counter(26), 1);

            for (int j = 0; j < 8; j++) {
                m_particles_new(index_remain, j) = m_particles(i, j);
            }
        }
        else // The particles escapes the subdomain
        {
            // Update the corresponding counter
            int index = Kokkos::atomic_fetch_add(&counter(buffer_index), 1);

            // Check if the particle is leaving the global domain
            bool is_xmin = xp < xmin;
            bool is_xmax = xp > xmax;
            bool is_ymin = yp < ymin;
            bool is_ymax = yp > ymax;
            bool is_zmin = zp < zmin;
            bool is_zmax = zp > zmax;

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
    auto bufRBN  = this->particles_bufR[BN];
    auto bufRBE  = this->particles_bufR[BE];
    auto bufRBS  = this->particles_bufR[BS];
    auto bufRBW  = this->particles_bufR[BW];
    auto bufRBNE = this->particles_bufR[BNE];
    auto bufRBSE = this->particles_bufR[BSE];
    auto bufRBSW = this->particles_bufR[BSW];
    auto bufRBNW = this->particles_bufR[BNW];
    auto bufRB   = this->particles_bufR[B];
    auto bufRN   = this->particles_bufR[N];
    auto bufRE   = this->particles_bufR[E];
    auto bufRS   = this->particles_bufR[S];
    auto bufRW   = this->particles_bufR[W];
    auto bufRNE  = this->particles_bufR[NE];
    auto bufRSE  = this->particles_bufR[SE];
    auto bufRSW  = this->particles_bufR[SW];
    auto bufRNW  = this->particles_bufR[NW];
    auto bufRFN  = this->particles_bufR[FN];
    auto bufRFE  = this->particles_bufR[FE];
    auto bufRFS  = this->particles_bufR[FS];
    auto bufRFW  = this->particles_bufR[FW];
    auto bufRFNE = this->particles_bufR[FNE];
    auto bufRFSE = this->particles_bufR[FSE];
    auto bufRFSW = this->particles_bufR[FSW];
    auto bufRFNW = this->particles_bufR[FNW];
    auto bufRF   = this->particles_bufR[F];

    // Synchronize before MPI call
    Kokkos::fence();

    // BACK
    MPI_Sendrecv(bufSBN.data() , Nparticle_out_host(0) *8, MPI_DOUBLE, neighbors[0] ,  0, bufRFS.data() , Nparticle_in_host(19)*8, MPI_DOUBLE, neighbors[19], 0 , comm, &status);
    MPI_Sendrecv(bufSBE.data() , Nparticle_out_host(1) *8, MPI_DOUBLE, neighbors[1] ,  1, bufRFW.data() , Nparticle_in_host(20)*8, MPI_DOUBLE, neighbors[20], 1 , comm, &status);
    MPI_Sendrecv(bufSBS.data() , Nparticle_out_host(2) *8, MPI_DOUBLE, neighbors[2] ,  2, bufRFN.data() , Nparticle_in_host(17)*8, MPI_DOUBLE, neighbors[17], 2 , comm, &status);
    MPI_Sendrecv(bufSBW.data() , Nparticle_out_host(3) *8, MPI_DOUBLE, neighbors[3] ,  3, bufRFE.data() , Nparticle_in_host(18)*8, MPI_DOUBLE, neighbors[18], 3 , comm, &status);
    MPI_Sendrecv(bufSBNE.data(), Nparticle_out_host(4) *8, MPI_DOUBLE, neighbors[4] ,  4, bufRFSW.data(), Nparticle_in_host(23)*8, MPI_DOUBLE, neighbors[23], 4 , comm, &status);
    MPI_Sendrecv(bufSBSE.data(), Nparticle_out_host(5) *8, MPI_DOUBLE, neighbors[5] ,  5, bufRFNW.data(), Nparticle_in_host(24)*8, MPI_DOUBLE, neighbors[24], 5 , comm, &status);
    MPI_Sendrecv(bufSBSW.data(), Nparticle_out_host(6) *8, MPI_DOUBLE, neighbors[6] ,  6, bufRFNE.data(), Nparticle_in_host(21)*8, MPI_DOUBLE, neighbors[21], 6 , comm, &status);
    MPI_Sendrecv(bufSBNW.data(), Nparticle_out_host(7) *8, MPI_DOUBLE, neighbors[7] ,  7, bufRFSE.data(), Nparticle_in_host(22)*8, MPI_DOUBLE, neighbors[22], 7 , comm, &status);
    MPI_Sendrecv(bufSB.data()  , Nparticle_out_host(8) *8, MPI_DOUBLE, neighbors[8] ,  8, bufRF.data()  , Nparticle_in_host(25)*8, MPI_DOUBLE, neighbors[25], 8 , comm, &status);
    // CENTER
    MPI_Sendrecv(bufSN.data()  , Nparticle_out_host(9) *8, MPI_DOUBLE, neighbors[9] ,  9, bufRS.data()  , Nparticle_in_host(11)*8, MPI_DOUBLE, neighbors[11], 9 , comm, &status);
    MPI_Sendrecv(bufSE.data()  , Nparticle_out_host(10)*8, MPI_DOUBLE, neighbors[10], 10, bufRW.data()  , Nparticle_in_host(12)*8, MPI_DOUBLE, neighbors[12], 10, comm, &status);
    MPI_Sendrecv(bufSS.data()  , Nparticle_out_host(11)*8, MPI_DOUBLE, neighbors[11], 11, bufRN.data()  , Nparticle_in_host(9) *8, MPI_DOUBLE, neighbors[9] , 11, comm, &status);
    MPI_Sendrecv(bufSW.data()  , Nparticle_out_host(12)*8, MPI_DOUBLE, neighbors[12], 12, bufRE.data()  , Nparticle_in_host(10)*8, MPI_DOUBLE, neighbors[10], 12, comm, &status);
    MPI_Sendrecv(bufSNE.data() , Nparticle_out_host(13)*8, MPI_DOUBLE, neighbors[13], 13, bufRSW.data() , Nparticle_in_host(15)*8, MPI_DOUBLE, neighbors[15], 13, comm, &status);
    MPI_Sendrecv(bufSSE.data() , Nparticle_out_host(14)*8, MPI_DOUBLE, neighbors[14], 14, bufRNW.data() , Nparticle_in_host(16)*8, MPI_DOUBLE, neighbors[16], 14, comm, &status);
    MPI_Sendrecv(bufSSW.data() , Nparticle_out_host(15)*8, MPI_DOUBLE, neighbors[15], 15, bufRNE.data() , Nparticle_in_host(13)*8, MPI_DOUBLE, neighbors[13], 15, comm, &status);
    MPI_Sendrecv(bufSNW.data() , Nparticle_out_host(16)*8, MPI_DOUBLE, neighbors[16], 16, bufRSE.data() , Nparticle_in_host(14)*8, MPI_DOUBLE, neighbors[14], 16, comm, &status);
    // FRONT
    MPI_Sendrecv(bufSFN.data() , Nparticle_out_host(17)*8, MPI_DOUBLE, neighbors[17], 17, bufRBS.data() , Nparticle_in_host(2) *8, MPI_DOUBLE, neighbors[2] , 17, comm, &status);
    MPI_Sendrecv(bufSFE.data() , Nparticle_out_host(18)*8, MPI_DOUBLE, neighbors[18], 18, bufRBW.data() , Nparticle_in_host(3) *8, MPI_DOUBLE, neighbors[3] , 18, comm, &status);
    MPI_Sendrecv(bufSFS.data() , Nparticle_out_host(19)*8, MPI_DOUBLE, neighbors[19], 19, bufRBN.data() , Nparticle_in_host(0) *8, MPI_DOUBLE, neighbors[0] , 19, comm, &status);
    MPI_Sendrecv(bufSFW.data() , Nparticle_out_host(20)*8, MPI_DOUBLE, neighbors[20], 20, bufRBE.data() , Nparticle_in_host(1) *8, MPI_DOUBLE, neighbors[1] , 20, comm, &status);
    MPI_Sendrecv(bufSFNE.data(), Nparticle_out_host(21)*8, MPI_DOUBLE, neighbors[21], 21, bufRBSW.data(), Nparticle_in_host(6) *8, MPI_DOUBLE, neighbors[6] , 21, comm, &status);
    MPI_Sendrecv(bufSFSE.data(), Nparticle_out_host(22)*8, MPI_DOUBLE, neighbors[22], 22, bufRBNW.data(), Nparticle_in_host(7) *8, MPI_DOUBLE, neighbors[7] , 22, comm, &status);
    MPI_Sendrecv(bufSFSW.data(), Nparticle_out_host(23)*8, MPI_DOUBLE, neighbors[23], 23, bufRBNE.data(), Nparticle_in_host(4) *8, MPI_DOUBLE, neighbors[4] , 23, comm, &status);
    MPI_Sendrecv(bufSFNW.data(), Nparticle_out_host(24)*8, MPI_DOUBLE, neighbors[24], 24, bufRBSE.data(), Nparticle_in_host(5) *8, MPI_DOUBLE, neighbors[5] , 24, comm, &status);
    MPI_Sendrecv(bufSF.data()  , Nparticle_out_host(25)*8, MPI_DOUBLE, neighbors[25], 25, bufRB.data()  , Nparticle_in_host(8) *8, MPI_DOUBLE, neighbors[8] , 25, comm, &status);

    //--------------------------------------------------------------------------------//
    // Step 4: Update the new particle array with the received particles
    //--------------------------------------------------------------------------------//

    int Ntemp = counter_host(26);

    // Collect all received buffers into an array
    ZeltronArray1D<double> all_recv_buffers[] = {bufRBN, bufRBE, bufRBS, bufRBW, bufRBNE, bufRBSE, bufRBSW, bufRBNW, bufRB,
                                                 bufRN , bufRE , bufRS , bufRW , bufRNE , bufRSE , bufRSW , bufRNW ,
                                                 bufRFN, bufRFE, bufRFS, bufRFW, bufRFNE, bufRFSE, bufRFSW, bufRFNW, bufRF};

    // Loop over each buffer and stich them to the particle array
    for (int ibuff = 0; ibuff < 26; ++ibuff)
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
Mpi3D::~Mpi3D()
{
    
}