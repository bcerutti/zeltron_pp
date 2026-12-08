//************************************************************************************//
// Zeltron++: A particle-in-cell code to explore relativistic plasma astrophysics
// Copyright (C) 2024 Benoit Cerutti (IPAG/CNRS) and contributors (see AUTHORS file)
// Licensed under CeCILL 2.1 License, see LICENSE for more information
//************************************************************************************//

/**
 * @file arrays.hpp
 * @brief Defines the multidimensional zeltron++ arrays used throughout the code, in particular to store the fields, currents, and particle data.
 * @note They are convenient aliases for Kokkos views defined on the device or the host.
 */

#pragma once

#include "zeltron.hpp"
#include <Kokkos_ScatterView.hpp>

// Arrays defined on the device
template <typename T> using ZeltronArray1D = Kokkos::View<T*   , Layout, Device>;
template <typename T> using ZeltronArray2D = Kokkos::View<T**  , Layout, Device>;
template <typename T> using ZeltronArray3D = Kokkos::View<T*** , Layout, Device>;
template <typename T> using ZeltronArray4D = Kokkos::View<T****, Layout, Device>;

// Particle arrays defined on the device with left layout for best performance
template <typename T> using ZeltronParticleArray = Kokkos::View<T**, Kokkos::LayoutLeft, Device>;

// Arrays defined on the Host
template <typename T> using ZeltronHostArray1D = Kokkos::View<T*   , Kokkos::LayoutRight, Kokkos::HostSpace>;
template <typename T> using ZeltronHostArray2D = Kokkos::View<T**  , Kokkos::LayoutRight, Kokkos::HostSpace>;
template <typename T> using ZeltronHostArray3D = Kokkos::View<T*** , Kokkos::LayoutRight, Kokkos::HostSpace>;
template <typename T> using ZeltronHostArray4D = Kokkos::View<T****, Kokkos::LayoutRight, Kokkos::HostSpace>;

// Atomic arrays
template <typename T> using ZeltronAtomicArray1D = Kokkos::View<T*   , Layout, Device, Kokkos::MemoryTraits<Kokkos::Atomic>>;
template <typename T> using ZeltronAtomicArray2D = Kokkos::View<T**  , Layout, Device, Kokkos::MemoryTraits<Kokkos::Atomic>>;
template <typename T> using ZeltronAtomicArray3D = Kokkos::View<T*** , Layout, Device, Kokkos::MemoryTraits<Kokkos::Atomic>>;
template <typename T> using ZeltronAtomicArray4D = Kokkos::View<T****, Layout, Device, Kokkos::MemoryTraits<Kokkos::Atomic>>;

// Scatter arrays
template <typename T> using ZeltronScatterArray1D = Kokkos::Experimental::ScatterView<T*   , Layout, Device>;
template <typename T> using ZeltronScatterArray2D = Kokkos::Experimental::ScatterView<T**  , Layout, Device>;
template <typename T> using ZeltronScatterArray3D = Kokkos::Experimental::ScatterView<T*** , Layout, Device>;
template <typename T> using ZeltronScatterArray4D = Kokkos::Experimental::ScatterView<T****, Layout, Device>;

