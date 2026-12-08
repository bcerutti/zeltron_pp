//************************************************************************************//
// Zeltron++: A particle-in-cell code to explore relativistic plasma astrophysics
// Copyright (C) 2024 Benoit Cerutti (IPAG/CNRS) and contributors (see AUTHORS file)
// Licensed under CeCILL 2.1 License, see LICENSE for more information
//************************************************************************************//

/**
 * @file random.hpp
 * @brief Create a Kokkos random pool for random number generation.
 * @note Can be seeded using a fixed seed or the system clock time.
 */

#pragma once

#include "zeltron.hpp"
#include <Kokkos_Random.hpp>
#include <ctime>

inline Kokkos::Random_XorShift64_Pool<> generate_random_pool(int seed_initial, bool use_clock) 
{

    // Declare seed
    unsigned int set_seed;

    if (use_clock) {
    // Seed generated using the clock time (for production runs)
    set_seed = static_cast<unsigned int>(std::time(nullptr)) + seed_initial;
    } 
    else {
    // Fixed seed (for reproducibility in test cases)
    set_seed = 123456789 + seed_initial;
    }

    // Return random pool
    return Kokkos::Random_XorShift64_Pool<>(set_seed);

}