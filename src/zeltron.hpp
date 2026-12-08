//************************************************************************************//
// Zeltron++: A particle-in-cell code to explore relativistic plasma astrophysics
// Copyright (C) 2024 Benoit Cerutti (IPAG/CNRS) and contributors (see AUTHORS file)
// Licensed under CeCILL 2.1 License, see LICENSE for more information
//************************************************************************************//

/**
 * @file zeltron.hpp
 * @brief Core header for Zeltron++: type aliases, execution policies, and global includes.
 * 
 * This file defines the Kokkos execution space, memory layout, and loop pattern
 * enumeration used throughout the code. It also pulls in all utility headers
 * (loops, arrays, reductions, random) and global constants and input parameters.
 * 
 * @note Adapted from the Idefix-code by G. Lesur et al.
 */

#pragma once

#include <Kokkos_Core.hpp>
#include <iostream>
#include <cstdint>
#ifdef WITH_MPI
#include <mpi.h>
#endif

// Default Kokkos execution space (CPU or GPU depending on build).
using Device = Kokkos::DefaultExecutionSpace;

// Memory layout for Kokkos views (Right: C++ row-major style, Left: Fortran column-major style).
using Layout = Kokkos::LayoutRight;

// Type of loops we admit in zeltron (see loop.hpp for details)
enum class LoopPattern { SIMDFOR, RANGE, MDRANGE, TPX, TPTTRTVR, UNDEFINED };

#include "utils/loop.hpp"
#include "utils/arrays.hpp"
#include "utils/reduce.hpp"
#include "utils/random.hpp"
#include "constants.hpp"
#include "initialize.hpp"
#include "grid/metric.hpp"
#include "grid/spacing.hpp"
