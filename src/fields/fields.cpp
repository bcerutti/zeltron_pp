//************************************************************************************//
// Zeltron++: A particle-in-cell code to explore relativistic plasma astrophysics
// Copyright (C) 2024 Benoit Cerutti (IPAG/CNRS) and contributors (see AUTHORS file)
// Licensed under CeCILL 2.1 License, see LICENSE for more information
//************************************************************************************//

#include "fields/fields.hpp"
#include "setups/setup.hpp"

using namespace constants;

//************************************************************************************//
// The constructor
//************************************************************************************//
Fields::Fields(const Grid *mygrid, Mpi *mpi, const Currents *currents) : m_grid(mygrid), m_mpi(mpi), m_currents(currents)
{

    // Time interval
    this->m_dt = m_grid->get_dt();

    // Allocate the magnetic flux function per MPI process (for 2D simulations)
    if (m_mpi->dim == 2) {
        this->flux_function = ZeltronArray3D<double>("flux_function", m_mpi->size_x, m_mpi->size_y, m_mpi->size_z);
    }

}

//************************************************************************************//
// The FDTD solver
//************************************************************************************//

void Fields::pushE(double it, double step, Setup *setup)
{
    // Do nothing, see specific implementations in the derived class Fields_sr
}

void Fields::pushB(double it, double step, Setup *setup)
{
    // Do nothing, see specific implementations in the derived class Fields_sr
}

//************************************************************************************//
// The FDTD solver in GRPIC
//************************************************************************************//

void Fields::GRpushD(ZeltronArray3D<double> &Dx, ZeltronArray3D<double> &Dy, ZeltronArray3D<double> &Dz,
                     ZeltronArray3D<double> &Jx, ZeltronArray3D<double> &Jy, ZeltronArray3D<double> &Jz, double it, double step, Setup *setup)
{
    // Do nothing, see specific implementations in the derived class Fields_gr
}

void Fields::GRpushB(ZeltronArray3D<double> &Bx, ZeltronArray3D<double> &By, ZeltronArray3D<double> &Bz, double it, double step, Setup *setup)
{
    // Do nothing, see specific implementations in the derived class Fields_gr
}

//************************************************************************************//
// Compute the auxiliary fields E_i and H_i (for GRPIC)
//************************************************************************************//

void Fields::computeE(ZeltronArray3D<double> &Dx, ZeltronArray3D<double> &Dy, ZeltronArray3D<double> &Dz,
                         ZeltronArray3D<double> &Hx, ZeltronArray3D<double> &Hy, ZeltronArray3D<double> &Hz, Setup *setup)
{
    // Do nothing, see specific implementations in the derived class Fields_gr
}

void Fields::computeH(ZeltronArray3D<double> &Bx, ZeltronArray3D<double> &By, ZeltronArray3D<double> &Bz,
                         ZeltronArray3D<double> &Dx, ZeltronArray3D<double> &Dy, ZeltronArray3D<double> &Dz, Setup *setup)
{
    // Do nothing, see specific implementations in the derived class Fields_gr
}

//************************************************************************************//
// Compute field at half time step
//************************************************************************************//

void Fields::half(ZeltronArray3D<double> &Ex1, ZeltronArray3D<double> &Ey1, ZeltronArray3D<double> &Ez1,
                  ZeltronArray3D<double> &Ex2, ZeltronArray3D<double> &Ey2, ZeltronArray3D<double> &Ez2)
{
    
    zeltron_for("half_field", m_mpi->i_min, m_mpi->i_max, m_mpi->j_min, m_mpi->j_max, m_mpi->k_min, m_mpi->k_max, KOKKOS_LAMBDA(int i, int j, int k) {
        Ex1(i,j,k) = 0.5 * (Ex1(i,j,k) + Ex2(i,j,k));
        Ey1(i,j,k) = 0.5 * (Ey1(i,j,k) + Ey2(i,j,k));
        Ez1(i,j,k) = 0.5 * (Ez1(i,j,k) + Ez2(i,j,k));
    });

}

//************************************************************************************//
// Electric field boundary conditions
//************************************************************************************//
void Fields::boundariesE(ZeltronArray3D<double> &m_Ex, ZeltronArray3D<double> &m_Ey, ZeltronArray3D<double> &m_Ez, Setup *setup)
{

    // Copy the boundary conditions on the device
    auto bc = setup->bc;

    // Simulation dimension
    auto dim     = this->m_mpi->dim;
    auto MPI_dim = this->m_mpi->MPI_dim;

    // Load the number of grid cells per MPI process
    auto NCXp = m_mpi->NCXp;
    auto NCYp = m_mpi->NCYp;
    auto NCZp = m_mpi->NCZp;

    // Load the grid
    auto xgp = this->m_grid->xgp;
    auto ygp = this->m_grid->ygp;
    auto zgp = this->m_grid->zgp;

    // Check if the MPI domain touches a global boundary
    bool is_xmin = ( m_grid->xgp_host(1)      == params.xmin );
    bool is_xmax = ( m_grid->xgp_host(NCXp+1) == params.xmax );
    bool is_ymin = ( m_grid->ygp_host(1)      == params.ymin );
    bool is_ymax = ( m_grid->ygp_host(NCYp+1) == params.ymax );
    bool is_zmin = ( m_grid->zgp_host(1)      == params.zmin );
    bool is_zmax = ( m_grid->zgp_host(NCZp+1) == params.zmax );

    // Apply boundary conditions
    // Along the x-direction
    zeltron_for("Xboundary_Efield", m_mpi->j_min, m_mpi->j_max, m_mpi->k_min, m_mpi->k_max, KOKKOS_LAMBDA(int j, int k) {

    #ifndef WITH_MPI

        //--------------------------------------------------------------------------------//
        // 1. Periodic boundary conditions (by default with MPI)
        //--------------------------------------------------------------------------------//

        if (bc.fields_xmin == 1) {
        // x=xmin
        m_Ex(0,j,k) = m_Ex(NCXp,j,k);
        m_Ey(0,j,k) = m_Ey(NCXp,j,k);
        m_Ez(0,j,k) = m_Ez(NCXp,j,k);
        }

        if (bc.fields_xmax == 1) {
        // x=xmax
        m_Ex(NCXp+2,j,k) = m_Ex(2,j,k);
        m_Ey(NCXp+2,j,k) = m_Ey(2,j,k);
        m_Ez(NCXp+2,j,k) = m_Ez(2,j,k);
        }

    #endif

        //--------------------------------------------------------------------------------//
        // 2. Perfect conductor boundary conditions
        //--------------------------------------------------------------------------------//

        if (bc.fields_xmin == 2) {
        // x=xmin
        // Inside the conductor the E field vanishes
        m_Ex(0,j,k) = 0.0 * is_xmin + m_Ex(0,j,k) * !is_xmin;
        m_Ey(0,j,k) = 0.0 * is_xmin + m_Ey(0,j,k) * !is_xmin;
        m_Ez(0,j,k) = 0.0 * is_xmin + m_Ez(0,j,k) * !is_xmin;
        // Tangential components should also be zero
        m_Ey(1,j,k) = 0.0 * is_xmin + m_Ey(1,j,k) * !is_xmin;
        m_Ez(1,j,k) = 0.0 * is_xmin + m_Ez(1,j,k) * !is_xmin;
        }

        if (bc.fields_xmax == 2) {
        // x=xmax
        // Inside the conductor the E field vanishes
        m_Ex(NCXp+2,j,k) = 0.0 * is_xmax + m_Ex(NCXp+2,j,k) * !is_xmax;
        m_Ex(NCXp+1,j,k) = 0.0 * is_xmax + m_Ex(NCXp+1,j,k) * !is_xmax;
        m_Ey(NCXp+2,j,k) = 0.0 * is_xmax + m_Ey(NCXp+2,j,k) * !is_xmax;
        m_Ez(NCXp+2,j,k) = 0.0 * is_xmax + m_Ez(NCXp+2,j,k) * !is_xmax;
        // Tangential components should also be zero
        m_Ey(NCXp+1,j,k) = 0.0 * is_xmax + m_Ey(NCXp+1,j,k) * !is_xmax;
        m_Ez(NCXp+1,j,k) = 0.0 * is_xmax + m_Ez(NCXp+1,j,k) * !is_xmax;
        }

        //--------------------------------------------------------------------------------//
        // 3. and 4. Zero-gradient boundary conditions
        //--------------------------------------------------------------------------------//

        if ( (bc.fields_xmin == 3) || (bc.fields_xmin == 4) || (bc.fields_xmin == 6) ) {
        // x=xmin
        m_Ex(0,j,k) = m_Ex(1,j,k) * is_xmin + m_Ex(0,j,k) * !is_xmin;
        m_Ey(0,j,k) = m_Ey(1,j,k) * is_xmin + m_Ey(0,j,k) * !is_xmin;
        m_Ez(1,j,k) = m_Ez(2,j,k) * is_xmin + m_Ez(1,j,k) * !is_xmin;
        m_Ez(0,j,k) = m_Ez(1,j,k) * is_xmin + m_Ez(0,j,k) * !is_xmin;
        }

        if ( (bc.fields_xmax == 3) || (bc.fields_xmax == 4) || (bc.fields_xmax == 6) ) {
        // x=xmax
        m_Ex(NCXp+2,j,k) = m_Ex(NCXp+1,j,k) * is_xmax + m_Ex(NCXp+2,j,k) * !is_xmax;
        m_Ey(NCXp+2,j,k) = m_Ey(NCXp+1,j,k) * is_xmax + m_Ey(NCXp+2,j,k) * !is_xmax;
        m_Ez(NCXp+2,j,k) = m_Ez(NCXp+1,j,k) * is_xmax + m_Ez(NCXp+2,j,k) * !is_xmax;
        }

    });

    // Along the y-direction
    zeltron_for("Yboundary_Efield", m_mpi->i_min, m_mpi->i_max, m_mpi->k_min, m_mpi->k_max, KOKKOS_LAMBDA(int i, int k) {

    if (dim > 1 && MPI_dim < 2) {

        //--------------------------------------------------------------------------------//
        // 1. Periodic boundary conditions (by default with MPI)
        //--------------------------------------------------------------------------------//

        if (bc.fields_ymin == 1) {
        // y=ymin
        m_Ex(i,0,k) = m_Ex(i,NCYp,k);
        m_Ey(i,0,k) = m_Ey(i,NCYp,k);
        m_Ez(i,0,k) = m_Ez(i,NCYp,k);
        }

        if (bc.fields_ymax == 1) {
        // y=ymax
        m_Ex(i,NCYp+2,k) = m_Ex(i,2,k);
        m_Ey(i,NCYp+2,k) = m_Ey(i,2,k);
        m_Ez(i,NCYp+2,k) = m_Ez(i,2,k);
        }

    }

        //--------------------------------------------------------------------------------//
        // 2. Perfect conductor boundary conditions
        //--------------------------------------------------------------------------------//

        if (bc.fields_ymin == 2) {
        // y=ymin
        // Inside the conductor the E field vanishes
        m_Ex(i,0,k) = 0.0 * is_ymin + m_Ex(i,0,k) * !is_ymin;
        m_Ey(i,0,k) = 0.0 * is_ymin + m_Ey(i,0,k) * !is_ymin;
        m_Ez(i,0,k) = 0.0 * is_ymin + m_Ez(i,0,k) * !is_ymin;
        // Tangential components should also be zero
        m_Ex(i,1,k) = 0.0 * is_ymin + m_Ex(i,1,k) * !is_ymin;
        m_Ez(i,1,k) = 0.0 * is_ymin + m_Ez(i,1,k) * !is_ymin;
        }

        if (bc.fields_ymax == 2) {
        // y=ymax
        // Inside the conductor the E field vanishes
        m_Ex(i,NCYp+2,k) = 0.0 * is_ymax + m_Ex(i,NCYp+2,k) * !is_ymax;
        m_Ey(i,NCYp+2,k) = 0.0 * is_ymax + m_Ey(i,NCYp+2,k) * !is_ymax;
        m_Ey(i,NCYp+1,k) = 0.0 * is_ymax + m_Ey(i,NCYp+1,k) * !is_ymax;
        m_Ez(i,NCYp+2,k) = 0.0 * is_ymax + m_Ez(i,NCYp+2,k) * !is_ymax;
        // Tangential components should also be zero
        m_Ex(i,NCYp+1,k) = 0.0 * is_ymax + m_Ex(i,NCYp+1,k) * !is_ymax;
        m_Ez(i,NCYp+1,k) = 0.0 * is_ymax + m_Ez(i,NCYp+1,k) * !is_ymax;
        }

        //--------------------------------------------------------------------------------//
        // 3. and 4. Zero-gradient boundary conditions
        //--------------------------------------------------------------------------------//
        
        if ( (bc.fields_ymin == 3) || (bc.fields_ymin == 4) || (bc.fields_ymin == 6) ) {
        // y=ymin
        m_Ex(i,0,k) = m_Ex(i,1,k) * is_ymin + m_Ex(i,0,k) * !is_ymin;
        m_Ey(i,0,k) = m_Ey(i,1,k) * is_ymin + m_Ey(i,0,k) * !is_ymin;
        m_Ez(i,0,k) = m_Ez(i,1,k) * is_ymin + m_Ez(i,0,k) * !is_ymin;
        }

        if ( (bc.fields_ymax == 3) || (bc.fields_ymax == 4) || (bc.fields_ymax == 6) ) {
        // y=ymax
        m_Ex(i,NCYp+2,k) = m_Ex(i,NCYp+1,k) * is_ymax + m_Ex(i,NCYp+2,k) * !is_ymax;
        m_Ey(i,NCYp+2,k) = m_Ey(i,NCYp+1,k) * is_ymax + m_Ey(i,NCYp+2,k) * !is_ymax;
        m_Ez(i,NCYp+2,k) = m_Ez(i,NCYp+1,k) * is_ymax + m_Ez(i,NCYp+2,k) * !is_ymax;
        }

        //--------------------------------------------------------------------------------//
        // 5. Axis boundary conditions
        //--------------------------------------------------------------------------------//
        if (bc.fields_ymin == 5) {
        // y=ymin (axis)
        m_Ex(i,0,k) =  m_Ex(i,2,k) * is_ymin + m_Ex(i,0,k) * !is_ymin;
        m_Ex(i,1,k) =  m_Ex(i,2,k) * is_ymin + m_Ex(i,1,k) * !is_ymin;
        m_Ey(i,0,k) = -m_Ey(i,1,k) * is_ymin + m_Ey(i,0,k) * !is_ymin;
        m_Ez(i,0,k) = -m_Ez(i,2,k) * is_ymin + m_Ez(i,0,k) * !is_ymin;
        m_Ez(i,1,k) =  0.0         * is_ymin + m_Ez(i,1,k) * !is_ymin;
        }

        if (bc.fields_ymax == 5) {
        // y=ymax (axis)
        m_Ex(i,NCYp+2,k) =  m_Ex(i,NCYp,k) * is_ymax + m_Ex(i,NCYp+2,k) * !is_ymax;
        m_Ex(i,NCYp+1,k) =  m_Ex(i,NCYp,k) * is_ymax + m_Ex(i,NCYp+1,k) * !is_ymax;
        m_Ey(i,NCYp+1,k) = -m_Ey(i,NCYp,k) * is_ymax + m_Ey(i,NCYp+1,k) * !is_ymax;
        m_Ez(i,NCYp+1,k) =  0.0            * is_ymax + m_Ez(i,NCYp+1,k) * !is_ymax;
        m_Ez(i,NCYp+2,k) = -m_Ez(i,NCYp,k) * is_ymax + m_Ez(i,NCYp+2,k) * !is_ymax;
        }

    });

    // Along the z-direction
    zeltron_for("Zboundary_Efield", m_mpi->i_min, m_mpi->i_max, m_mpi->j_min, m_mpi->j_max, KOKKOS_LAMBDA(int i, int j) {

    if (dim > 2 && MPI_dim < 3) {

        //--------------------------------------------------------------------------------//
        // 1. Periodic boundary conditions (by default with MPI)
        //--------------------------------------------------------------------------------//

        if (bc.fields_zmin == 1) {
        // z=zmin
        m_Ex(i,j,0) = m_Ex(i,j,NCZp);
        m_Ey(i,j,0) = m_Ey(i,j,NCZp);
        m_Ez(i,j,0) = m_Ez(i,j,NCZp);
        }

        if (bc.fields_zmax == 1) {
        // z=zmax
        m_Ex(i,j,NCZp+2) = m_Ex(i,j,2);
        m_Ey(i,j,NCZp+2) = m_Ey(i,j,2);
        m_Ez(i,j,NCZp+2) = m_Ez(i,j,2);
        }

    }

        //--------------------------------------------------------------------------------//
        // 2. Perfect conductor boundary conditions
        //--------------------------------------------------------------------------------//

        if (bc.fields_zmin == 2) {
        // z=zmin
        // Inside the conductor the E field vanishes
        m_Ex(i,j,0) = 0.0 * is_zmin + m_Ex(i,j,0) * !is_zmin;
        m_Ey(i,j,0) = 0.0 * is_zmin + m_Ey(i,j,0) * !is_zmin;
        m_Ez(i,j,0) = 0.0 * is_zmin + m_Ez(i,j,0) * !is_zmin;
        // Tangential components should also be zero
        m_Ex(i,j,1) = 0.0 * is_zmin + m_Ex(i,j,1) * !is_zmin;
        m_Ey(i,j,1) = 0.0 * is_zmin + m_Ey(i,j,1) * !is_zmin;
        }

        if (bc.fields_zmax == 2) {
        // z=zmax
        // Inside the conductor the E field vanishes
        m_Ex(i,j,NCZp+2) = 0.0 * is_zmax + m_Ex(i,j,NCZp+2) * !is_zmax;
        m_Ey(i,j,NCZp+2) = 0.0 * is_zmax + m_Ey(i,j,NCZp+2) * !is_zmax;
        m_Ez(i,j,NCZp+2) = 0.0 * is_zmax + m_Ez(i,j,NCZp+2) * !is_zmax;
        m_Ez(i,j,NCZp+1) = 0.0 * is_zmax + m_Ez(i,j,NCZp+1) * !is_zmax;
        // Tangential components should also be zero
        m_Ex(i,j,NCZp+1) = 0.0 * is_zmax + m_Ex(i,j,NCZp+1) * !is_zmax;
        m_Ey(i,j,NCZp+1) = 0.0 * is_zmax + m_Ey(i,j,NCZp+1) * !is_zmax;
        }

        //--------------------------------------------------------------------------------//
        // 3. and 4. Zero-gradient boundary conditions
        //--------------------------------------------------------------------------------//
        
        if ( (bc.fields_zmin == 3) || (bc.fields_zmin == 4 ) || (bc.fields_zmin == 6) ) {
        // z=zmin
        m_Ex(i,j,0) = m_Ex(i,j,1) * is_zmin + m_Ex(i,j,0) * !is_zmin;
        m_Ey(i,j,0) = m_Ey(i,j,1) * is_zmin + m_Ey(i,j,0) * !is_zmin;
        m_Ez(i,j,0) = m_Ez(i,j,1) * is_zmin + m_Ez(i,j,0) * !is_zmin;
        }

        if ( (bc.fields_zmax == 3) || (bc.fields_zmax == 4) || (bc.fields_zmax == 6) ) {
        // z=zmax
        m_Ex(i,j,NCZp+2) = m_Ex(i,j,NCZp+1) * is_zmax + m_Ex(i,j,NCZp+2) * !is_zmax;
        m_Ey(i,j,NCZp+2) = m_Ey(i,j,NCZp+1) * is_zmax + m_Ey(i,j,NCZp+2) * !is_zmax;
        m_Ez(i,j,NCZp+2) = m_Ez(i,j,NCZp+1) * is_zmax + m_Ez(i,j,NCZp+2) * !is_zmax;
        }

    });


}

//************************************************************************************//
// Magnetic field boundary conditions
//************************************************************************************//
void Fields::boundariesB(ZeltronArray3D<double> &m_Bx, ZeltronArray3D<double> &m_By, ZeltronArray3D<double> &m_Bz, Setup *setup)
{

    // Copy the boundary conditions on the device
    auto bc = setup->bc;

    // Simulation dimension
    int dim     = this->m_mpi->dim;
    int MPI_dim = this->m_mpi->MPI_dim;

    // Load the number of grid cells per MPI process
    auto NCXp = m_mpi->NCXp;
    auto NCYp = m_mpi->NCYp;
    auto NCZp = m_mpi->NCZp;

    // Load the grid
    auto xgp = this->m_grid->xgp;
    auto ygp = this->m_grid->ygp;
    auto zgp = this->m_grid->zgp;

    // Check if the MPI domain touches a global boundary
    bool is_xmin = ( m_grid->xgp_host(1)      == params.xmin );
    bool is_xmax = ( m_grid->xgp_host(NCXp+1) == params.xmax );
    bool is_ymin = ( m_grid->ygp_host(1)      == params.ymin );
    bool is_ymax = ( m_grid->ygp_host(NCYp+1) == params.ymax );
    bool is_zmin = ( m_grid->zgp_host(1)      == params.zmin );
    bool is_zmax = ( m_grid->zgp_host(NCZp+1) == params.zmax );

    // Magnetic field boundary conditions
    // Along the x-direction
    zeltron_for("Xboundary_Bfield", m_mpi->j_min, m_mpi->j_max, m_mpi->k_min, m_mpi->k_max, KOKKOS_LAMBDA(int j, int k) {

    #ifndef WITH_MPI

        //--------------------------------------------------------------------------------//
        // 1. Periodic boundary conditions (by default with MPI)
        //--------------------------------------------------------------------------------//

        if (bc.fields_xmin == 1) {
        // x=xmin
        m_Bx(0,j,k) = m_Bx(NCXp,j,k);
        m_By(0,j,k) = m_By(NCXp,j,k);
        m_Bz(0,j,k) = m_Bz(NCXp,j,k);
        }

        if (bc.fields_xmax == 1) {
        // x=xmax
        m_Bx(NCXp+2,j,k) = m_Bx(2,j,k);
        m_By(NCXp+2,j,k) = m_By(2,j,k);
        m_Bz(NCXp+2,j,k) = m_Bz(2,j,k);
        }

    #endif

        //--------------------------------------------------------------------------------//
        // 2. Perfect conductor boundary conditions
        //--------------------------------------------------------------------------------//

        if (bc.fields_xmin == 2) {
        // x=xmin
        // Orthogonal components should be zero
        m_Bx(1,j,k) = 0.0 * is_xmin + m_Bx(1,j,k) * !is_xmin;
        }

        if (bc.fields_xmax == 2) {
        // x=xmax
        // Orthogonal components should be zero
        m_Bx(NCXp+1,j,k) = 0.0 * is_xmax + m_Bx(NCXp+1,j,k) * !is_xmax;
        }

        //--------------------------------------------------------------------------------//
        // 3. and 4. Zero-gradient boundary conditions
        //--------------------------------------------------------------------------------//
        
        if ( (bc.fields_xmin == 3) || (bc.fields_xmin == 4) || (bc.fields_xmin == 6) ) {
        // x=xmin
        m_Bx(0,j,k) = m_Bx(1,j,k) * is_xmin + m_Bx(0,j,k) * !is_xmin;
        m_By(0,j,k) = m_By(1,j,k) * is_xmin + m_By(0,j,k) * !is_xmin;
        m_Bz(0,j,k) = m_Bz(1,j,k) * is_xmin + m_Bz(0,j,k) * !is_xmin;
        }

        if ( (bc.fields_xmax == 3) || (bc.fields_xmax == 4) || (bc.fields_xmax == 6) ) {
        // x=xmax
        m_Bx(NCXp+2,j,k) = m_Bx(NCXp+1,j,k) * is_xmax + m_Bx(NCXp+2,j,k) * !is_xmax;
        m_By(NCXp+2,j,k) = m_By(NCXp+1,j,k) * is_xmax + m_By(NCXp+2,j,k) * !is_xmax;
        m_Bz(NCXp+2,j,k) = m_Bz(NCXp+1,j,k) * is_xmax + m_Bz(NCXp+2,j,k) * !is_xmax;
        }

    });

    // Along the y-direction
    zeltron_for("Yboundary_Bfield", m_mpi->i_min, m_mpi->i_max, m_mpi->k_min, m_mpi->k_max, KOKKOS_LAMBDA(int i, int k) {
    
    if (dim > 1 && MPI_dim < 2) {

        //--------------------------------------------------------------------------------//
        // 1. Periodic boundary conditions (by default with MPI)
        //--------------------------------------------------------------------------------//
        
        if (bc.fields_ymin == 1) {
        // y=ymin
        m_Bx(i,0,k) = m_Bx(i,NCYp,k);
        m_By(i,0,k) = m_By(i,NCYp,k);
        m_Bz(i,0,k) = m_Bz(i,NCYp,k);
        }

        if (bc.fields_ymax == 1) {
        // y=ymax
        m_Bx(i,NCYp+2,k) = m_Bx(i,2,k);
        m_By(i,NCYp+2,k) = m_By(i,2,k);
        m_Bz(i,NCYp+2,k) = m_Bz(i,2,k);
        }

    }

        //--------------------------------------------------------------------------------//
        // 2. Perfect conductor boundary conditions
        //--------------------------------------------------------------------------------//

        if (bc.fields_ymin == 2) {
        // y=ymin
        // Orthogonal components should be zero
        m_By(i,1,k) = 0.0 * is_ymin + m_By(i,1,k) * !is_ymin;
        }

        if (bc.fields_ymax == 2) {
        // y=ymax
        // Orthogonal components should be zero
        m_By(i,NCYp+1,k) = 0.0 * is_ymax + m_By(i,NCYp+1,k) * !is_ymax;
        }

        //--------------------------------------------------------------------------------//
        // 3. and 4. Zero-gradient boundary conditions
        //--------------------------------------------------------------------------------//
        
        if ( (bc.fields_ymin == 3) || (bc.fields_ymin == 4) || (bc.fields_ymin == 6) ) {
        // y=ymin
        m_Bx(i,0,k) = m_Bx(i,1,k) * is_ymin + m_Bx(i,0,k) * !is_ymin;
        m_By(i,0,k) = m_By(i,1,k) * is_ymin + m_By(i,0,k) * !is_ymin;
        m_Bz(i,0,k) = m_Bz(i,1,k) * is_ymin + m_Bz(i,0,k) * !is_ymin;
        }

        if ( (bc.fields_ymax == 3) || (bc.fields_ymax == 4) || (bc.fields_ymax == 6) ) {
        // y=ymax
        m_Bx(i,NCYp+2,k) = m_Bx(i,NCYp+1,k) * is_ymax + m_Bx(i,NCYp+2,k) * !is_ymax;
        m_By(i,NCYp+2,k) = m_By(i,NCYp+1,k) * is_ymax + m_By(i,NCYp+2,k) * !is_ymax;
        m_Bz(i,NCYp+2,k) = m_Bz(i,NCYp+1,k) * is_ymax + m_Bz(i,NCYp+2,k) * !is_ymax;
        }

        //--------------------------------------------------------------------------------//
        // 5. Axis boundary conditions
        //--------------------------------------------------------------------------------//
        if (bc.fields_ymin == 5) {
        // y=ymin
        m_Bx(i,0,k) =  m_Bx(i,1,k) * is_ymin + m_Bx(i,0,k) * !is_ymin;
        m_By(i,0,k) = -m_By(i,2,k) * is_ymin + m_By(i,0,k) * !is_ymin;
        m_By(i,1,k) =  0.0         * is_ymin + m_By(i,1,k) * !is_ymin;
        m_Bz(i,0,k) = -m_Bz(i,1,k) * is_ymin + m_Bz(i,0,k) * !is_ymin;
        }

        if (bc.fields_ymax == 5) {
        // y=ymax
        m_Bx(i,NCYp+1,k) =  m_Bx(i,NCYp,k) * is_ymax + m_Bx(i,NCYp+1,k) * !is_ymax;
        m_By(i,NCYp+1,k) =  0.0            * is_ymax + m_By(i,NCYp+1,k) * !is_ymax;
        m_By(i,NCYp+2,k) = -m_By(i,NCYp,k) * is_ymax + m_By(i,NCYp+2,k) * !is_ymax;
        m_Bz(i,NCYp+1,k) = -m_Bz(i,NCYp,k) * is_ymax + m_Bz(i,NCYp+1,k) * !is_ymax;
        }


    });

    // Along the z-direction
    zeltron_for("Zboundary_Bfield", m_mpi->i_min, m_mpi->i_max, m_mpi->j_min, m_mpi->j_max, KOKKOS_LAMBDA(int i, int j) {
    
    if (dim > 2 && MPI_dim < 3) {

        //--------------------------------------------------------------------------------//
        // 1. Periodic boundary conditions (by default with MPI)
        //--------------------------------------------------------------------------------//

        if (bc.fields_zmin == 1) {
        // z=zmin
        m_Bx(i,j,0) = m_Bx(i,j,NCZp);
        m_By(i,j,0) = m_By(i,j,NCZp);
        m_Bz(i,j,0) = m_Bz(i,j,NCZp);
        }

        if (bc.fields_zmax == 1) {
        // z=zmax
        m_Bx(i,j,NCZp+2) = m_Bx(i,j,2);
        m_By(i,j,NCZp+2) = m_By(i,j,2);
        m_Bz(i,j,NCZp+2) = m_Bz(i,j,2);
        }

    }

        //--------------------------------------------------------------------------------//
        // 2. Perfect conductor boundary conditions
        //--------------------------------------------------------------------------------//

        if (bc.fields_zmin == 2) {
        // z=zmin
        // Orthogonal components should be zero
        m_Bz(i,j,1) = 0.0 * is_zmin + m_Bz(i,j,1) * !is_zmin;
        }

        if (bc.fields_zmax == 2) {
        // z=zmax
        // Orthogonal components should be zero
        m_Bz(i,j,NCZp+1) = 0.0 * is_zmax + m_Bz(i,j,NCZp+1) * !is_zmax;
        }

        //--------------------------------------------------------------------------------//
        // 3. and 4. Zero-gradient boundary conditions
        //--------------------------------------------------------------------------------//
        
        if ( (bc.fields_zmin == 3) || (bc.fields_zmin == 4) || (bc.fields_zmin == 6) ) {
        // z=zmin
        m_Bx(i,j,0) = m_Bx(i,j,1) * is_zmin + m_Bx(i,j,0) * !is_zmin;
        m_By(i,j,0) = m_By(i,j,1) * is_zmin + m_By(i,j,0) * !is_zmin;
        m_Bz(i,j,0) = m_Bz(i,j,1) * is_zmin + m_Bz(i,j,0) * !is_zmin;
        }

        if ( (bc.fields_zmax == 3) || (bc.fields_zmax == 4) || (bc.fields_zmax == 6) ) {
        // z=zmax
        m_Bx(i,j,NCZp+2) = m_Bx(i,j,NCZp+1) * is_zmax + m_Bx(i,j,NCZp+2) * !is_zmax;
        m_By(i,j,NCZp+2) = m_By(i,j,NCZp+1) * is_zmax + m_By(i,j,NCZp+2) * !is_zmax;
        m_Bz(i,j,NCZp+2) = m_Bz(i,j,NCZp+1) * is_zmax + m_Bz(i,j,NCZp+2) * !is_zmax;
        }

    });

}

//************************************************************************************//
// Destructor
//************************************************************************************//
Fields::~Fields()
{

}
