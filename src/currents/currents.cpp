//************************************************************************************//
// Zeltron++: A particle-in-cell code to explore relativistic plasma astrophysics
// Copyright (C) 2024 Benoit Cerutti (IPAG/CNRS) and contributors (see AUTHORS file)
// Licensed under CeCILL 2.1 License, see LICENSE for more information
//************************************************************************************//

#include "currents/currents.hpp"
#include "setups/setup.hpp"

using namespace constants;

//************************************************************************************//
// The constructor
//************************************************************************************//
Currents::Currents(const Grid *mygrid, Mpi *mpi) : m_grid(mygrid), m_mpi(mpi)
{

    // Allocate the current and charge densities
    this->m_Jx  = ZeltronArray3D<double>("Jx" , m_mpi->size_x, m_mpi->size_y, m_mpi->size_z);
    this->m_Jy  = ZeltronArray3D<double>("Jy" , m_mpi->size_x, m_mpi->size_y, m_mpi->size_z);
    this->m_Jz  = ZeltronArray3D<double>("Jz" , m_mpi->size_x, m_mpi->size_y, m_mpi->size_z);
    this->m_rho = ZeltronArray3D<double>("rho", m_mpi->size_x, m_mpi->size_y, m_mpi->size_z);

    // Allocate auxiliary arrays for GRPIC
    if (params.simulation == "GRPIC") {
        this->m_Jx0  = ZeltronArray3D<double>("Jx0", m_mpi->size_x, m_mpi->size_y, m_mpi->size_z);
        this->m_Jy0  = ZeltronArray3D<double>("Jy0", m_mpi->size_x, m_mpi->size_y, m_mpi->size_z);
        this->m_Jz0  = ZeltronArray3D<double>("Jz0", m_mpi->size_x, m_mpi->size_y, m_mpi->size_z);
        this->m_Jx1  = ZeltronArray3D<double>("Jx1", m_mpi->size_x, m_mpi->size_y, m_mpi->size_z);
        this->m_Jy1  = ZeltronArray3D<double>("Jy1", m_mpi->size_x, m_mpi->size_y, m_mpi->size_z);
        this->m_Jz1  = ZeltronArray3D<double>("Jz1", m_mpi->size_x, m_mpi->size_y, m_mpi->size_z);
    }

    if (params.filter_passes > 0) {
        // Allocate the temporary array for digital filtering
        filtered_current = ZeltronArray3D<double>("filtered_current", m_mpi->size_x, m_mpi->size_y, m_mpi->size_z);
    }

}

//************************************************************************************//
// Reset the currents
//************************************************************************************//
void Currents::reset()
{

    // Initialize the currents
    Kokkos::deep_copy(this->m_Jx , 0.0);
    Kokkos::deep_copy(this->m_Jy , 0.0);
    Kokkos::deep_copy(this->m_Jz , 0.0);
    Kokkos::deep_copy(this->m_rho, 0.0);

}

//************************************************************************************//
// Compute half-step currents for GRPIC simulations: J^{n+1/2} = 0.5 * (J^{n} + J^{n+1})
//************************************************************************************//
void Currents::half()
{

    // Calling all the currents
    // J^{n+1/2}
    auto Jx  = this->m_Jx;
    auto Jy  = this->m_Jy;
    auto Jz  = this->m_Jz;
    // J^{n}
    auto Jx0 = this->m_Jx0;
    auto Jy0 = this->m_Jy0;
    auto Jz0 = this->m_Jz0;
    // J^{n+1}
    auto Jx1 = this->m_Jx1;
    auto Jy1 = this->m_Jy1;
    auto Jz1 = this->m_Jz1;

    zeltron_for("half_current", m_mpi->i_min, m_mpi->i_max, m_mpi->j_min, m_mpi->j_max, m_mpi->k_min, m_mpi->k_max, KOKKOS_LAMBDA(int i, int j, int k) {
        Jx(i,j,k) = 0.5 * (Jx0(i,j,k) + Jx1(i,j,k));
        Jy(i,j,k) = 0.5 * (Jy0(i,j,k) + Jy1(i,j,k));
        Jz(i,j,k) = 0.5 * (Jz0(i,j,k) + Jz1(i,j,k));
    });

}

//************************************************************************************//
// Add and match the contributions from neighboring MPI domains
//************************************************************************************//
void Currents::boundary_conditions(Setup *setup)
{

    #ifdef WITH_MPI
    // Apply MPI communications to add the contributions from neighboring domains
    m_mpi->currents(this->m_Jx);
    m_mpi->currents(this->m_Jy);
    m_mpi->currents(this->m_Jz);
    m_mpi->currents(this->m_rho);
    #endif

    // Calling the currents
    auto m_Jx  = this->m_Jx;
    auto m_Jy  = this->m_Jy;
    auto m_Jz  = this->m_Jz;
    auto m_rho = this->m_rho;
    
    #ifndef WITH_MPI

        auto NCXp = m_mpi->NCXp;

        zeltron_for("Xboundary_rhoJ", m_mpi->j_min, m_mpi->j_max, m_mpi->k_min, m_mpi->k_max, KOKKOS_LAMBDA(int j, int k) {

            // Periodic boundary conditions
            m_Jx(1     , j, k) += m_Jx(NCXp+1, j, k);
            m_Jx(2     , j, k) += m_Jx(NCXp+2, j, k);
            m_Jx(NCXp+1, j, k)  = m_Jx(1     , j, k);
            m_Jx(NCXp  , j, k) += m_Jx(0     , j, k);

            m_Jy(1     , j, k) += m_Jy(NCXp+1, j, k);
            m_Jy(2     , j, k) += m_Jy(NCXp+2, j, k);
            m_Jy(NCXp+1, j, k)  = m_Jy(1     , j, k);
            m_Jy(NCXp  , j, k) += m_Jy(0     , j, k);

            m_Jz(1     , j, k) += m_Jz(NCXp+1, j, k);
            m_Jz(2     , j, k) += m_Jz(NCXp+2, j, k);
            m_Jz(NCXp+1, j, k)  = m_Jz(1     , j, k);
            m_Jz(NCXp  , j, k) += m_Jz(0     , j, k);

            m_rho(1     , j, k) += m_rho(NCXp+1, j, k);
            m_rho(2     , j, k) += m_rho(NCXp+2, j, k);
            m_rho(NCXp+1, j, k)  = m_rho(1     , j, k);
            m_rho(NCXp  , j, k) += m_rho(0     , j, k);

        });

    #endif

    if (m_mpi->dim > 1 && m_mpi->MPI_dim < 2) {

        auto NCYp = m_mpi->NCYp;

        zeltron_for("Yboundary_rhoJ", m_mpi->i_min, m_mpi->i_max, m_mpi->k_min, m_mpi->k_max, KOKKOS_LAMBDA(int i, int k) {

            // Periodic boundary conditions
            m_Jx(i, 1     , k) += m_Jx(i, NCYp+1, k);
            m_Jx(i, 2     , k) += m_Jx(i, NCYp+2, k);
            m_Jx(i, NCYp+1, k)  = m_Jx(i, 1     , k);
            m_Jx(i, NCYp  , k) += m_Jx(i, 0     , k);

            m_Jy(i, 1     , k) += m_Jy(i, NCYp+1, k);
            m_Jy(i, 2     , k) += m_Jy(i, NCYp+2, k);
            m_Jy(i, NCYp+1, k)  = m_Jy(i, 1     , k);
            m_Jy(i, NCYp  , k) += m_Jy(i, 0     , k);

            m_Jz(i, 1     , k) += m_Jz(i, NCYp+1, k);
            m_Jz(i, 2     , k) += m_Jz(i, NCYp+2, k);
            m_Jz(i, NCYp+1, k)  = m_Jz(i, 1     , k);
            m_Jz(i, NCYp  , k) += m_Jz(i, 0     , k);

            m_rho(i, 1     , k) += m_rho(i, NCYp+1, k);
            m_rho(i, 2     , k) += m_rho(i, NCYp+2, k);
            m_rho(i, NCYp+1, k)  = m_rho(i, 1     , k);
            m_rho(i, NCYp  , k) += m_rho(i, 0     , k);

        });

    }

    if (m_mpi->dim > 2 && m_mpi->MPI_dim < 3) {

        auto NCZp = m_mpi->NCZp;

        zeltron_for("Zboundary_rhoJ", m_mpi->i_min, m_mpi->i_max, m_mpi->j_min, m_mpi->j_max, KOKKOS_LAMBDA(int i, int j) {

            // Periodic boundary conditions
            m_Jx(i, j, 1     ) += m_Jx(i, j, NCZp+1);
            m_Jx(i, j, 2     ) += m_Jx(i, j, NCZp+2);
            m_Jx(i, j, NCZp+1)  = m_Jx(i, j, 1     );
            m_Jx(i, j, NCZp  ) += m_Jx(i, j, 0     );

            m_Jy(i, j, 1     ) += m_Jy(i, j, NCZp+1);
            m_Jy(i, j, 2     ) += m_Jy(i, j, NCZp+2);
            m_Jy(i, j, NCZp+1)  = m_Jy(i, j, 1     );
            m_Jy(i, j, NCZp  ) += m_Jy(i, j, 0     );

            m_Jz(i, j, 1     ) += m_Jz(i, j, NCZp+1);
            m_Jz(i, j, 2     ) += m_Jz(i, j, NCZp+2);
            m_Jz(i, j, NCZp+1)  = m_Jz(i, j, 1     );
            m_Jz(i, j, NCZp  ) += m_Jz(i, j, 0     );

            m_rho(i, j, 1     ) += m_rho(i, j, NCZp+1);
            m_rho(i, j, 2     ) += m_rho(i, j, NCZp+2);
            m_rho(i, j, NCZp+1)  = m_rho(i, j, 1     );
            m_rho(i, j, NCZp  ) += m_rho(i, j, 0     );

        });
    }

    // Then match the boundaries
    this->match_boundaries(this->m_Jx , setup);
    this->match_boundaries(this->m_Jy , setup);
    this->match_boundaries(this->m_Jz , setup);
    this->match_boundaries(this->m_rho, setup);

}

//************************************************************************************//
// Match the currents at the boundaries
//************************************************************************************//
void Currents::match_boundaries(ZeltronArray3D<double> &m_current, Setup *setup)
{

    // Load the boundary conditions parameters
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

    #ifdef WITH_MPI
    // Apply MPI communications to match the currents at the MPI boundaries
    // Important for current filtering
    m_mpi->fields(m_current);
    #endif

    // Check if the MPI domain touches a global boundary
    bool is_xmin = ( m_grid->xgp_host(1)      == params.xmin );
    bool is_xmax = ( m_grid->xgp_host(NCXp+1) == params.xmax );
    bool is_ymin = ( m_grid->ygp_host(1)      == params.ymin );
    bool is_ymax = ( m_grid->ygp_host(NCYp+1) == params.ymax );
    bool is_zmin = ( m_grid->zgp_host(1)      == params.zmin );
    bool is_zmax = ( m_grid->zgp_host(NCZp+1) == params.zmax );

    // Apply boundary conditions
    // Along the x-direction
    zeltron_for("match_Xboundary", m_mpi->j_min, m_mpi->j_max, m_mpi->k_min, m_mpi->k_max, KOKKOS_LAMBDA(int j, int k) {
    
    #ifndef WITH_MPI

        //--------------------------------------------------------------------------------//
        // 1. Periodic boundary conditions (by default with MPI)
        //--------------------------------------------------------------------------------//

        if (bc.fields_xmin == 1) {
        // x=xmin
        m_current(0,j,k)  =  m_current(NCXp,j,k);
        }

        if (bc.fields_xmax == 1) {
        // x=xmax
        m_current(NCXp+2,j,k)  =  m_current(2,j,k);
        }

    #endif

        //--------------------------------------------------------------------------------//
        // 2. If NOT periodic: Apply zero-gradient boundary conditions
        //--------------------------------------------------------------------------------//

        if (bc.fields_xmin != 1) {
        // x=xmin
        m_current(0,j,k)  =  m_current(1,j,k) * is_xmin +  m_current(0,j,k) * !is_xmin;
        }

        if (bc.fields_xmax != 1) {
        // x=xmax
        m_current(NCXp+2,j,k)  =  m_current(NCXp+1,j,k) * is_xmax +  m_current(NCXp+2,j,k) * !is_xmax;
        }

    });

    // Along the y-direction
    zeltron_for("match_Yboundary", m_mpi->i_min, m_mpi->i_max, m_mpi->k_min, m_mpi->k_max, KOKKOS_LAMBDA(int i, int k) {
    
    if (dim > 1 && MPI_dim < 2) {

        //--------------------------------------------------------------------------------//
        // 1. Periodic boundary conditions (by default with MPI)
        //--------------------------------------------------------------------------------//

        if (bc.fields_ymin == 1) {
        // y=ymin
        m_current(i,0,k)  =  m_current(i,NCYp,k);
        }

        if (bc.fields_ymax == 1) {
        // y=ymax
        m_current(i,NCYp+2,k)  =  m_current(i,2,k);
        }

    }

        //--------------------------------------------------------------------------------//
        // 2. If NOT periodic: Apply zero-gradient boundary conditions
        //--------------------------------------------------------------------------------//

        if (bc.fields_ymin != 1) {
        // y=ymin
        m_current(i,0,k)  =  m_current(i,1,k) * is_ymin +  m_current(i,0,k) * !is_ymin;
        }

        if (bc.fields_ymax != 1) {
        // y=ymax
        m_current(i,NCYp+2,k)  =  m_current(i,NCYp+1,k) * is_ymax +  m_current(i,NCYp+2,k) * !is_ymax;
        }

    });

    // Along the z-direction
    zeltron_for("match_Zboundary", m_mpi->i_min, m_mpi->i_max, m_mpi->j_min, m_mpi->j_max, KOKKOS_LAMBDA(int i, int j) {
    
    if (dim > 2 && MPI_dim < 3) {

        //--------------------------------------------------------------------------------//
        // 1. Periodic boundary conditions (by default with MPI)
        //--------------------------------------------------------------------------------//

        if (bc.fields_zmin == 1) {
        // z=zmin
        m_current(i,j,0)  =  m_current(i,j,NCZp);
        }

        if (bc.fields_zmax == 1) {
        // z=zmax
        m_current(i,j,NCZp+2)  =  m_current(i,j,2);
        }

    }

        //--------------------------------------------------------------------------------//
        // 2. If NOT periodic: Apply zero-gradient boundary conditions
        //--------------------------------------------------------------------------------//
        
        if (bc.fields_zmin != 1) {
        // z=zmin
        m_current(i,j,0)  =  m_current(i,j,1) * is_zmin +  m_current(i,j,0) * !is_zmin;
        }

        if (bc.fields_zmax != 1) {
        // z=zmax
        m_current(i,j,NCZp+2)  =  m_current(i,j,NCZp+1) * is_zmax +  m_current(i,j,NCZp+2) * !is_zmax;
        }

    });

}

//************************************************************************************//
// Filter the currents
//************************************************************************************//
void Currents::filter_currents(Setup *setup)
{

    // Apply multiple passes of the digital filter
    for (int pass = 0; pass < params.filter_passes; pass++) {
        this->digital_filter(this->m_Jx, setup);
        this->digital_filter(this->m_Jy, setup);
        this->digital_filter(this->m_Jz, setup);
    }
}

//************************************************************************************//
// Isotropic digital filter
//************************************************************************************//
void Currents::digital_filter(ZeltronArray3D<double> &m_current, Setup *setup)
{

    // Simulation dimensions
    int dim = this->m_mpi->dim;

    // Calling the temporary array
    auto filtered_current = this->filtered_current;
    Kokkos::deep_copy(filtered_current, 0.0);

    zeltron_for("filter_current", m_mpi->i_min, m_mpi->i_max, m_mpi->j_min, m_mpi->j_max, m_mpi->k_min, m_mpi->k_max, KOKKOS_LAMBDA(int i, int j, int k) {

        if (dim == 1) {
            filtered_current(i,j,k) = 0.25 * m_current(i-1, j, k) + 0.50 * m_current(i, j, k) + 0.25 * m_current(i+1, j, k);
        } 
        else if (dim == 2) {
            filtered_current(i,j,k) = 0.0625 * m_current(i-1, j-1, k) + 0.1250 * m_current(i, j-1, k) + 0.0625 * m_current(i+1, j-1, k)
                                    + 0.1250 * m_current(i-1, j  , k) + 0.2500 * m_current(i, j  , k) + 0.1250 * m_current(i+1, j  , k)
                                    + 0.0625 * m_current(i-1, j+1, k) + 0.1250 * m_current(i, j+1, k) + 0.0625 * m_current(i+1, j+1, k);
        } 
        else if (dim == 3) {
            filtered_current(i,j,k) = 0.015625 * m_current(i-1, j-1, k-1) + 0.031250 * m_current(i, j-1, k-1) + 0.015625 * m_current(i+1, j-1, k-1)
                                    + 0.031250 * m_current(i-1, j  , k-1) + 0.062500 * m_current(i, j  , k-1) + 0.031250 * m_current(i+1, j  , k-1)
                                    + 0.015625 * m_current(i-1, j+1, k-1) + 0.031250 * m_current(i, j+1, k-1) + 0.015625 * m_current(i+1, j+1, k-1)
                                    + 0.031250 * m_current(i-1, j-1, k  ) + 0.062500 * m_current(i, j-1, k  ) + 0.031250 * m_current(i+1, j-1, k  )
                                    + 0.062500 * m_current(i-1, j  , k  ) + 0.125000 * m_current(i, j  , k  ) + 0.062500 * m_current(i+1, j  , k  )
                                    + 0.031250 * m_current(i-1, j+1, k  ) + 0.062500 * m_current(i, j+1, k  ) + 0.031250 * m_current(i+1, j+1, k  )
                                    + 0.015625 * m_current(i-1, j-1, k+1) + 0.031250 * m_current(i, j-1, k+1) + 0.015625 * m_current(i+1, j-1, k+1)
                                    + 0.031250 * m_current(i-1, j  , k+1) + 0.062500 * m_current(i, j  , k+1) + 0.031250 * m_current(i+1, j  , k+1)
                                    + 0.015625 * m_current(i-1, j+1, k+1) + 0.031250 * m_current(i, j+1, k+1) + 0.015625 * m_current(i+1, j+1, k+1);
        }

    });

    // Match the boundaries after filtering
    this->match_boundaries(this->filtered_current, setup);

    // Update the current
    Kokkos::deep_copy(m_current, filtered_current);

}

//************************************************************************************//
// Destructor
//************************************************************************************//
Currents::~Currents()
{

}