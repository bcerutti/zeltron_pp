//************************************************************************************//
// Zeltron++: A particle-in-cell code to explore relativistic plasma astrophysics
// Copyright (C) 2024 Benoit Cerutti (IPAG/CNRS) and contributors (see AUTHORS file)
// Licensed under CeCILL 2.1 License, see LICENSE for more information
//************************************************************************************//

/**
 * @file damping.hpp
 * @brief Functions for applying fields and particle weights damping in absorbing layers.
 */
 
#pragma once

#include "zeltron.hpp"
#include "setups/boundary_conditions.hpp"

namespace Damping

{

    /**
     * @brief Damping factor for the resistive layer (if applicable) based on a prescribed conductivity profile.
     * @param strength : Damping strength
     * @param x, y, z  : grid location
     * @param bc       : Boundary conditions for the fields and absorbing layer parameters
     * @return damping factor at the given location: 1 for no damping, 0 for full damping.
     */
    KOKKOS_INLINE_FUNCTION
    static double factor(const double strength, const double x, const double y, const double z, const BoundaryConditions &bc)
    {
        
        // Absorbing boundaries parameters
        double x_abs_min = bc.x_abs_min;
        double x_abs_max = bc.x_abs_max;
        double width_x   = bc.width_x;

        double y_abs_min = bc.y_abs_min;
        double y_abs_max = bc.y_abs_max;
        double width_y   = bc.width_y;

        double z_abs_min = bc.z_abs_min;
        double z_abs_max = bc.z_abs_max;
        double width_z   = bc.width_z;

        bool is_xmin = (bc.fields_xmin == 4 || bc.fields_xmin == 6);
        bool is_xmax = (bc.fields_xmax == 4 || bc.fields_xmax == 6);
        bool is_ymin = (bc.fields_ymin == 4 || bc.fields_ymin == 6);
        bool is_ymax = (bc.fields_ymax == 4 || bc.fields_ymax == 6);
        bool is_zmin = (bc.fields_zmin == 4 || bc.fields_zmin == 6);
        bool is_zmax = (bc.fields_zmax == 4 || bc.fields_zmax == 6);

        // Absorbing coefficients
        double damping_xmin = is_xmin ? ((x < x_abs_min) ? Kokkos::exp(- strength * Kokkos::pow( (x_abs_min - x) / width_x , 3.0)) : 1.0) : 1.0;
        double damping_xmax = is_xmax ? ((x > x_abs_max) ? Kokkos::exp(- strength * Kokkos::pow( (x - x_abs_max) / width_x , 3.0)) : 1.0) : 1.0;
        double damping_ymin = is_ymin ? ((y < y_abs_min) ? Kokkos::exp(- strength * Kokkos::pow( (y_abs_min - y) / width_y , 3.0)) : 1.0) : 1.0;
        double damping_ymax = is_ymax ? ((y > y_abs_max) ? Kokkos::exp(- strength * Kokkos::pow( (y - y_abs_max) / width_y , 3.0)) : 1.0) : 1.0;
        double damping_zmin = is_zmin ? ((z < z_abs_min) ? Kokkos::exp(- strength * Kokkos::pow( (z_abs_min - z) / width_z , 3.0)) : 1.0) : 1.0;
        double damping_zmax = is_zmax ? ((z > z_abs_max) ? Kokkos::exp(- strength * Kokkos::pow( (z - z_abs_max) / width_z , 3.0)) : 1.0) : 1.0;
        
        // Return the total damping factor
        return damping_xmin * damping_xmax * damping_ymin * damping_ymax * damping_zmin * damping_zmax;

    }

} // end namespace Damping