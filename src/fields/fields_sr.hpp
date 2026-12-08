//************************************************************************************//
// Zeltron++: A particle-in-cell code to explore relativistic plasma astrophysics
// Copyright (C) 2024 Benoit Cerutti (IPAG/CNRS) and contributors (see AUTHORS file)
// Licensed under CeCILL 2.1 License, see LICENSE for more information
//************************************************************************************//

/**
 * @file fields_sr.hpp
 * @brief This derived class implements the standard Finite Difference Time Domain (FDTD) method by Yee (1966) in flat spacetime.
 */

#pragma once

#include "fields/fields.hpp"

class Fields_sr : public Fields
{

    public:

    // Constructor, allocate the fields
    Fields_sr(const Grid *mygrid, Mpi *mpi, const Currents *currents);
    
    // Update the E and B fields using the FDTD method
    void pushE(double it, double step, Setup *setup) override;
    void pushB(double it, double step, Setup *setup) override;

    // Computes the divergence of the fields
    void divergence() override;
    
    // Computes the magnetic flux function (for 2D simulations)
    void magnetic_flux_function() override;

    // Destructor
    ~Fields_sr() override;

    // E and B defined in the base class and should be understood as physical components
    // The temporary buffers are used to store the covariant components E_i and B_i.

    private:

};
