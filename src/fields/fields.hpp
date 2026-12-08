//************************************************************************************//
// Zeltron++: A particle-in-cell code to explore relativistic plasma astrophysics
// Copyright (C) 2024 Benoit Cerutti (IPAG/CNRS) and contributors (see AUTHORS file)
// Licensed under CeCILL 2.1 License, see LICENSE for more information
//************************************************************************************//

/**
 * @file fields.hpp
 * @brief This base class manages the electromagnetic fields, their evolution, and their boundary conditions.
 * @note  Two derived classes are implemented for classical PIC and GRPIC.
 */

#pragma once

#include "zeltron.hpp"
#include "grid/grid.hpp"
#include "mpi/mpi.hpp"
#include "currents/currents.hpp"

// Forward declaration
class Setup;

class Fields
{

    public:

    // Constructor, allocate the fields
    Fields(const Grid *mygrid, Mpi *mpi, const Currents *currents);
    
    // Update the E and B fields using the FDTD method in PIC
    virtual void pushE(double it, double step, Setup *setup);
    virtual void pushB(double it, double step, Setup *setup);

    // Update D^i using the FDTD method in GRPIC
    virtual void GRpushD(ZeltronArray3D<double> &Dx, ZeltronArray3D<double> &Dy, ZeltronArray3D<double> &Dz,
                         ZeltronArray3D<double> &Jx, ZeltronArray3D<double> &Jy, ZeltronArray3D<double> &Jz, double it, double step, Setup *setup);

    // Update B^i using the FDTD method in GRPIC
    virtual void GRpushB(ZeltronArray3D<double> &Bx, ZeltronArray3D<double> &By, ZeltronArray3D<double> &Bz, double it, double step, Setup *setup);

    // Compute the E and B fields from D and H (for GRPIC)
    virtual void computeE(ZeltronArray3D<double> &Dx, ZeltronArray3D<double> &Dy, ZeltronArray3D<double> &Dz,
                          ZeltronArray3D<double> &Hx, ZeltronArray3D<double> &Hy, ZeltronArray3D<double> &Hz, Setup *setup);

    virtual void computeH(ZeltronArray3D<double> &Bx, ZeltronArray3D<double> &By, ZeltronArray3D<double> &Bz,
                          ZeltronArray3D<double> &Dx, ZeltronArray3D<double> &Dy, ZeltronArray3D<double> &Dz, Setup *setup);

    // Compute field at half time step
    void half(ZeltronArray3D<double> &Ex1, ZeltronArray3D<double> &Ey1, ZeltronArray3D<double> &Ez1,
              ZeltronArray3D<double> &Ex2, ZeltronArray3D<double> &Ey2, ZeltronArray3D<double> &Ez2);

    // Apply standard boundary conditions
    void boundariesE(ZeltronArray3D<double> &Ex, ZeltronArray3D<double> &Ey, ZeltronArray3D<double> &Ez, Setup *setup); // Applies to E and D
    void boundariesB(ZeltronArray3D<double> &Bx, ZeltronArray3D<double> &By, ZeltronArray3D<double> &Bz, Setup *setup); // Applies to B and H

    // Computes the divergence of the fields
    virtual void divergence() = 0;
    
    // Computes the magnetic flux function (for 2D simulations)
    virtual void magnetic_flux_function() = 0;

    // Destructor
    virtual ~Fields();

    // Define the fields as 3D arrays on the device using Kokkos views
    ZeltronArray3D<double> m_Ex, m_Ey, m_Ez; // Physical components in PIC, E_i in GRPIC
    ZeltronArray3D<double> m_Bx, m_By, m_Bz; // Physical components in PIC, B^i in GRPIC

    // GRPIC only: Define the fields D^i and H_i (see derived class Fields_gr)
    ZeltronArray3D<double> m_Dx, m_Dy, m_Dz;
    ZeltronArray3D<double> m_Hx, m_Hy, m_Hz;

    // Initial fields: E(t=0) or D(t=0) in GRPIC, and B(t=0)
    ZeltronArray3D<double> m_Ex0, m_Ey0, m_Ez0; // in PIC only (physical components)
    ZeltronArray3D<double> m_Dx0, m_Dy0, m_Dz0; // in GRPIC only (D^i)
    ZeltronArray3D<double> m_Bx0, m_By0, m_Bz0; // in PIC (physical) and GRPIC (B^i)
    
    // Define buffer field arrays for the field solver
    ZeltronArray3D<double> m_Ex1, m_Ey1, m_Ez1; // in PIC only (physical components)
    ZeltronArray3D<double> m_Dx1, m_Dy1, m_Dz1; // in GRPIC only (D^i)
    ZeltronArray3D<double> m_Bx1, m_By1, m_Bz1; // in PIC (physical) and GRPIC (B^i)

    // Divergence of B and E (for PIC) and divergence of D (for GRPIC)
    ZeltronArray3D<double> divB, divE, divD;

    // Magnetic flux function
    ZeltronArray3D<double> flux_function;

    protected:

    // Grid
    const Grid *m_grid;

    // MPI
    Mpi *m_mpi;

    // Currents
    const Currents *m_currents;

    // time interval
    double m_dt;

};
