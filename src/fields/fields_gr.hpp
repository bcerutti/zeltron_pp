//************************************************************************************//
// Zeltron++: A particle-in-cell code to explore relativistic plasma astrophysics
// Copyright (C) 2024 Benoit Cerutti (IPAG/CNRS) and contributors (see AUTHORS file)
// Licensed under CeCILL 2.1 License, see LICENSE for more information
//************************************************************************************//

/**
 * @file fields_gr.hpp
 * @brief This derived class adapts the standard Finite Difference Time Domain (FDTD) method by Yee (1966) to general relativity.
 */

#pragma once

#include "fields/fields.hpp"

class Fields_gr : public Fields
{

    public:

    // Constructor, allocate the fields
    Fields_gr(const Grid *mygrid, Mpi *mpi, const Currents *currents);
    
    // Fill metric determinants on the Yee mesh for the computeE and computeH methods
    void fill_metric_determinants();

    // Update D^i using the FDTD method
    void GRpushD(ZeltronArray3D<double> &Dx, ZeltronArray3D<double> &Dy, ZeltronArray3D<double> &Dz,
                 ZeltronArray3D<double> &Jx, ZeltronArray3D<double> &Jy, ZeltronArray3D<double> &Jz, double it, double step, Setup *setup) override;

    // Update B^i using the FDTD method
    void GRpushB(ZeltronArray3D<double> &Bx, ZeltronArray3D<double> &By, ZeltronArray3D<double> &Bz, double it, double step, Setup *setup) override;

    // Compute the auxiliary field E_i
    void computeE(ZeltronArray3D<double> &Dx, ZeltronArray3D<double> &Dy, ZeltronArray3D<double> &Dz, 
                  ZeltronArray3D<double> &Bx, ZeltronArray3D<double> &By, ZeltronArray3D<double> &Bz, Setup *setup) override;

    // Compute the auxiliary field H_i
    void computeH(ZeltronArray3D<double> &Bx, ZeltronArray3D<double> &By, ZeltronArray3D<double> &Bz,
                  ZeltronArray3D<double> &Dx, ZeltronArray3D<double> &Dy, ZeltronArray3D<double> &Dz, Setup *setup) override;

    // Computes the divergence of the fields
    void divergence() override;
    
    // Computes the magnetic flux function (for 2D simulations)
    void magnetic_flux_function() override;

    // Destructor
    ~Fields_gr() override;

    // "E" and "B" defined in the base class should be understood in GR as E_i and B^i
    // Define the D^i and H_i fields as defined in Komissarov, MNRAS 350, 427 (2004)
    
    private:

    // Store sqrt_htilde in private arrays on the yee mesh for the computeE and computeH methods
    ZeltronArray3D<double> shDx, shDy, shDz;
    ZeltronArray3D<double> shBx, shBy, shBz;
    
};
