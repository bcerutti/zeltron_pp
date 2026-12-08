//************************************************************************************//
// Zeltron++: A particle-in-cell code to explore relativistic plasma astrophysics
// Copyright (C) 2024 Benoit Cerutti (IPAG/CNRS) and contributors (see AUTHORS file)
// Licensed under CeCILL 2.1 License, see LICENSE for more information
//************************************************************************************//

/**
 * @file spacing.hpp
 * @brief Functions to compute grid spacing.
 * @note You can add here your own grid spacing here if needed
 */

#pragma once

namespace Spacing 

{

enum class GridType { Uniform, Logarithmic };

// Convert grid spacing type from string to enum for usage in Kokkos kernels
// Note: string type cannot be used in Kokkos kernels
inline GridType get_grid_type(const std::string& grid) {
    if (grid == "uniform")     return GridType::Uniform;
    if (grid == "logarithmic") return GridType::Logarithmic;
    throw std::runtime_error("Unknown grid type: " + grid);
}

//************************************************************************************//
/**
 * @brief Compute a length for a given grid type
 * @param xmin, xmax : The spatial boundaries for which to compute the length
 * @param norm       : Normalizing length
 * @param type       : The grid type (GridType enum)
 * @return length
 */
//************************************************************************************//

KOKKOS_INLINE_FUNCTION
double length(double xmin, double xmax, double norm, GridType type) {
    // Uniform
    if (type == GridType::Uniform) {
        return (xmax - xmin) / norm;
    // Logarithmic
    } else if (type == GridType::Logarithmic) {
        return (Kokkos::log(xmax) - Kokkos::log(xmin)) / norm;
    }
    return 0.0;
}

//************************************************************************************//
/**
 * @brief Compute a position on a grid for a given grid type
 * @param xmin   : The minimum boundary of the grid
 * @param offset : spatial offset
 * @param dx     : The grid spacing
 * @param type   : The grid type (GridType enum)
 * @return position
 */
//************************************************************************************//

KOKKOS_INLINE_FUNCTION
double position(double xmin, double offset, double dx, GridType type) {
    // Uniform
    if (type == GridType::Uniform) {
        return xmin + offset * dx;
    // Logarithmic
    } else if (type == GridType::Logarithmic) {
        return xmin * Kokkos::exp( offset * dx );
    }
    return 0.0;
}

//************************************************************************************//
/**
 * @brief Get the cell index from the particle position
 * 
 * @param xpart : Particle position
 * @param xmin  : Minimum coordinates of the local grid
 * @param dx    : Grid spacing
 * @param type  : The grid type (GridType enum)
 * @return Cell index i
 */
//************************************************************************************//

KOKKOS_INLINE_FUNCTION
static int get_cell_index(const double xpart, const double xmin, const double dx, GridType type)
{
    // Uniform
    if (type == GridType::Uniform) {
        return int((xpart - xmin) / dx);
    }
    // Logarithmic
    else if (type == GridType::Logarithmic) {
        return int((Kokkos::log(xpart) - Kokkos::log(xmin)) / dx);
    }
    return 0;
}

} // end namespace Spacing