//************************************************************************************//
// Zeltron++: A particle-in-cell code to explore relativistic plasma astrophysics
// Copyright (C) 2024 Benoit Cerutti (IPAG/CNRS) and contributors (see AUTHORS file)
// Licensed under CeCILL 2.1 License, see LICENSE for more information
//************************************************************************************//

/**
 * @file reduce.hpp
 * @brief Defines the zeltron_reduce function for Kokkos parallel reductions with default loop patterns in 1D, 2D, 3D, and 4D. 
 * @note Adapted from the Idefix-code by G. Lesur et al. These shortcuts are largely inspired from K-Athena by P. Grete.
 */

#pragma once

#include <string>
#include "zeltron.hpp"

//************************************************************************************//
// 1D default loop pattern
//************************************************************************************//
template <typename Function, typename Reducer>
inline void zeltron_reduce(const std::string & NAME,
                const int & IB, const int & IE,
                Function function,
                Reducer redFunction) {
    Kokkos::parallel_reduce(NAME,
      Kokkos::RangePolicy<>(IB,IE), function, redFunction);
}

//************************************************************************************//
// 2D default loop pattern
//************************************************************************************//
template <typename Function, typename Reducer>
inline void zeltron_reduce(const std::string & NAME,
                const int & JB, const int & JE,
                const int & IB, const int & IE,
                Function function,
                Reducer redFunction) {
    // We only implement MDRange reductions here since the other implementations are too
    // complicated to be implemented for any reduction operator on any class
    Kokkos::parallel_reduce(NAME,
      Kokkos::MDRangePolicy<Kokkos::Rank<2, Kokkos::Iterate::Right, Kokkos::Iterate::Right>>
        ({JB,IB},{JE,IE}), function, redFunction);
}

//************************************************************************************//
// 3D default loop pattern
//************************************************************************************//
template <typename Function, typename Reducer>
inline void zeltron_reduce(const std::string & NAME,
                const int & KB, const int & KE,
                const int & JB, const int & JE,
                const int & IB, const int & IE,
                Function function,
                Reducer redFunction) {
    // We only implement MDRange reductions here since the other implementations are too
    // complicated to be implemented for any reduction operator on any class
    Kokkos::parallel_reduce(NAME,
      Kokkos::MDRangePolicy<Kokkos::Rank<3, Kokkos::Iterate::Right, Kokkos::Iterate::Right>>
        ({KB,JB,IB},{KE,JE,IE}), function, redFunction);
}

//************************************************************************************//
// 4D default loop pattern
//************************************************************************************//
template <typename Function, typename Reducer>
inline void zeltron_reduce(const std::string & NAME,
                const int & NB, const int & NE,
                const int & KB, const int & KE,
                const int & JB, const int & JE,
                const int & IB, const int & IE,
                Function function,
                Reducer redFunction) {
    // We only implement MDRange reductions here since the other implementations are too
    // complicated to be implemented for any reduction operator on any class
    Kokkos::parallel_reduce(NAME,
      Kokkos::MDRangePolicy<Kokkos::Rank<4, Kokkos::Iterate::Right, Kokkos::Iterate::Right>>
        ({NB,KB,JB,IB},{NE,KE,JE,IE}), function, redFunction);
}
