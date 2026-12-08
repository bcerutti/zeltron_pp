//************************************************************************************//
// Zeltron++: A particle-in-cell code to explore relativistic plasma astrophysics
// Copyright (C) 2024 Benoit Cerutti (IPAG/CNRS) and contributors (see AUTHORS file)
// Licensed under CeCILL 2.1 License, see LICENSE for more information
//************************************************************************************//

/**
 * @file boundary_conditions.hpp
 * @brief Structure for the boundary conditions parameters (fields, particles, absorbing layers).
 */

#pragma once

// Define a structure for the boundary conditions
struct BoundaryConditions {
    // Fields
    int fields_xmin;
    int fields_xmax;
    int fields_ymin;
    int fields_ymax;
    int fields_zmin;
    int fields_zmax;
    // Particles
    int particles_xmin;
    int particles_xmax;
    int particles_ymin;
    int particles_ymax;
    int particles_zmin;
    int particles_zmax;
    // Absorbing layer parameters (if applicable)
    double x_abs_min;
    double x_abs_max;
    double width_x;
    double y_abs_min;
    double y_abs_max;
    double width_y;
    double z_abs_min;
    double z_abs_max;
    double width_z;
};
