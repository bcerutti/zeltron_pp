//************************************************************************************//
// Zeltron++: A particle-in-cell code to explore relativistic plasma astrophysics
// Copyright (C) 2024 Benoit Cerutti (IPAG/CNRS) and contributors (see AUTHORS file)
// Licensed under CeCILL 2.1 License, see LICENSE for more information
//************************************************************************************//

/**
 * @file interpolation.hpp
 * @brief Functions for interpolating field values at arbitrary positions within the simulation grid.
 * @note Uses linear interpolation because it is usually good enough, but can be extended to higher-order interpolation if needed.
 * @param field : The 3D array of the field component to be interpolated (e.g., Ex, Ey, Ez, Bx, By, Bz).
 * @param particle : Particle data: x, y, z, ux, uy, uz, weight.
 * @param xgp, ygp, zgp : The 1D arrays of the grid node positions in each direction.
 * @param spacing = [dx, dy, dz] : grid spacing in each direction.
 * @param grid_x, grid_y, grid_z : grid types in each direction.
 * @param dim : The simulation dimension (1, 2, or 3).
 * @return The interpolated field value at the point (x, y, z).
 */

#pragma once

#include "zeltron.hpp"
#include "grid/grid.hpp"

namespace Interpolation
{

// Linear interpolation function
KOKKOS_INLINE_FUNCTION
static double linear(ZeltronArray3D<double> field, const double *particle,
                     ZeltronArray1D<double> xgp, ZeltronArray1D<double> ygp, ZeltronArray1D<double> zgp,
                     const double *spacing, Spacing::GridType gridx, Spacing::GridType gridy, Spacing::GridType gridz, int dim)
{
    double x = particle[0];
    double y = particle[1];
    double z = particle[2];

    // Get the cell index from the particle position
    int ix =             Spacing::get_cell_index(x, xgp(0), spacing[0], gridx);
    int iy = (dim > 1) ? Spacing::get_cell_index(y, ygp(0), spacing[1], gridy) : 0;
    int iz = (dim > 2) ? Spacing::get_cell_index(z, zgp(0), spacing[2], gridz) : 0;

    // Compute the linear interpolation factors
    double fx =             Spacing::length(xgp(ix), x, spacing[0], gridx);
    double fy = (dim > 1) ? Spacing::length(ygp(iy), y, spacing[1], gridy) : 0.0;
    double fz = (dim > 2) ? Spacing::length(zgp(iz), z, spacing[2], gridz) : 0.0;

    double interpolated_value = 0.0;

    // Return the interpolated field value

    //************************************************************************************//
    // 1D simulation
    //************************************************************************************//
    if (dim == 1) {
        interpolated_value = field(ix  , 0, 0) * (1.0 - fx) + 
                             field(ix+1, 0, 0) * fx;
    }

    //************************************************************************************//
    // 2D simulation
    //************************************************************************************//
    else if (dim == 2) {
        interpolated_value = field(ix  , iy  , 0) * (1.0 - fx) * (1.0 - fy) +
                             field(ix+1, iy  , 0) * fx * (1.0 - fy) +
                             field(ix  , iy+1, 0) * (1.0 - fx) * fy +
                             field(ix+1, iy+1, 0) * fx * fy;
    }
    
    //************************************************************************************//
    // 3D simulation
    //************************************************************************************//
    else if (dim == 3) {
        interpolated_value = field(ix,   iy,   iz  ) * (1.0 - fx) * (1.0 - fy) * (1.0 - fz) +
                             field(ix+1, iy,   iz  ) * fx * (1.0 - fy) * (1.0 - fz) +
                             field(ix,   iy+1, iz  ) * (1.0 - fx) * fy * (1.0 - fz) +
                             field(ix+1, iy+1, iz  ) * fx * fy * (1.0 - fz) +
                             field(ix,   iy,   iz+1) * (1.0 - fx) * (1.0 - fy) * fz +
                             field(ix+1, iy,   iz+1) * fx * (1.0 - fy) * fz +
                             field(ix,   iy+1, iz+1) * (1.0 - fx) * fy * fz +
                             field(ix+1, iy+1, iz+1) * fx * fy * fz;
    }

    return interpolated_value;

}

} // end namespace Interpolation