//************************************************************************************//
// Zeltron++: A particle-in-cell code to explore relativistic plasma astrophysics
// Copyright (C) 2024 Benoit Cerutti (IPAG/CNRS) and contributors (see AUTHORS file)
// Licensed under CeCILL 2.1 License, see LICENSE for more information
//************************************************************************************//

/**
 * @file deposition.hpp
 * @brief Charge-conserving current deposition following the "zigzag" method by Umeda et al., CPC 156, 73 (2003)
 * @note Kokkos views must be passed by value and not by reference inside a Kokkos kernel
 * @param Jx, Jy, Jz : Current density arrays
 * @param rho : Charge density array (only used for diagnostics)
 * @param xminp, yminp, zminp : Minimum coordinates of the local grid
 * @param particle_t1, particle_t2 : Particle positions at time t and t+dt (arrays of size 7: x, y, z, ux, uy, uz, weight)
 * @param charge : Particle charge
 * @param dx, dy, dz : Grid spacing
 * @param dt : Time step interval
 * @param dim : Simulation dimension
 * @param dump_divergences : Whether to deposit the charge density for the divergences diagnostics
 */

#pragma once

#include "zeltron.hpp"

namespace Deposition
{

KOKKOS_INLINE_FUNCTION
static void zigzag(ZeltronArray3D<double> Jx, ZeltronArray3D<double> Jy, ZeltronArray3D<double> Jz, ZeltronArray3D<double> rho,
                   ZeltronArray1D<double> xgp, ZeltronArray1D<double> ygp, ZeltronArray1D<double> zgp,
                   double *particle_t1, double *particle_t2,
                   const double charge, const double *spacing,
                   Spacing::GridType gridx, Spacing::GridType gridy, Spacing::GridType gridz,
                   const double dt, const int dim, const bool dump_divergences)
{

    // Grid spacing
    double dx = spacing[0];
    double dy = spacing[1];
    double dz = spacing[2];

    // Grid low boundary
    double xminp = xgp(0);
    double yminp = ygp(0);
    double zminp = zgp(0);

    // Get the cell index from the particle position at time t
    int i1 =             Spacing::get_cell_index(particle_t1[0], xminp, dx, gridx);
    int j1 = (dim > 1) ? Spacing::get_cell_index(particle_t1[1], yminp, dy, gridy) : 0;
    int k1 = (dim > 2) ? Spacing::get_cell_index(particle_t1[2], zminp, dz, gridz) : 0;

    // Get the cell index from the particle position at time t+dt
    int i2 =             Spacing::get_cell_index(particle_t2[0], xminp, dx, gridx);
    int j2 = (dim > 1) ? Spacing::get_cell_index(particle_t2[1], yminp, dy, gridy) : 0;
    int k2 = (dim > 2) ? Spacing::get_cell_index(particle_t2[2], zminp, dz, gridz) : 0;

    // Compute the particle positions in the computational space (substracted from the local domain boundaries *AND* the ghost cell)
    // at time t
    double x1 = Spacing::length(xminp, particle_t1[0], 1.0, gridx);
    double y1 = Spacing::length(yminp, particle_t1[1], 1.0, gridy);
    double z1 = Spacing::length(zminp, particle_t1[2], 1.0, gridz);
    // at time t+dt
    double x2 = Spacing::length(xminp, particle_t2[0], 1.0, gridx);
    double y2 = Spacing::length(yminp, particle_t2[1], 1.0, gridy);
    double z2 = Spacing::length(zminp, particle_t2[2], 1.0, gridz);

    // Get the particle weight
    double weight = particle_t2[6];

    // constant coefficient for the computation of fluxes
    double weight_times_charge_over_dt = weight * charge / dt;

    // Compute the position of the relay point in the computational space
    bool is_i1_equal_i2 = (i1 == i2);
    bool is_j1_equal_j2 = (j1 == j2);
    bool is_k1_equal_k2 = (k1 == k2);

    double xr = 0.5 * (x1 + x2) * is_i1_equal_i2 + Kokkos::max(i1 * dx, i2 * dx) * !is_i1_equal_i2;
    double yr = 0.5 * (y1 + y2) * is_j1_equal_j2 + Kokkos::max(j1 * dy, j2 * dy) * !is_j1_equal_j2;
    double zr = 0.5 * (z1 + z2) * is_k1_equal_k2 + Kokkos::max(k1 * dz, k2 * dz) * !is_k1_equal_k2;

    // Compute the first-order shape factors
    double Wx1 = (x1 + xr) / (2.0*dx) - i1;
    double Wy1 = (y1 + yr) / (2.0*dy) - j1;
    double Wz1 = (z1 + zr) / (2.0*dz) - k1;

    double Wx2 = (xr + x2) / (2.0*dx) - i2;
    double Wy2 = (yr + y2) / (2.0*dy) - j2;
    double Wz2 = (zr + z2) / (2.0*dz) - k2;

    // Convert position from the computational space to the physical space to compute fluxes
    // Relay point
    double xr_phys = Spacing::position(xminp, xr, 1.0, gridx);
    double yr_phys = Spacing::position(yminp, yr, 1.0, gridy);
    double zr_phys = Spacing::position(zminp, zr, 1.0, gridz);
    // Particle positions at time t
    double x1_phys = Spacing::position(xminp, x1, 1.0, gridx);
    double y1_phys = Spacing::position(yminp, y1, 1.0, gridy);
    double z1_phys = Spacing::position(zminp, z1, 1.0, gridz);
    // Particle positions at time t+dt
    double x2_phys = Spacing::position(xminp, x2, 1.0, gridx);
    double y2_phys = Spacing::position(yminp, y2, 1.0, gridy);
    double z2_phys = Spacing::position(zminp, z2, 1.0, gridz);

    // Compute the fluxes
    double Fx1 = weight_times_charge_over_dt * (xr_phys - x1_phys);
    double Fy1 = weight_times_charge_over_dt * (yr_phys - y1_phys);
    double Fz1 = weight_times_charge_over_dt * (zr_phys - z1_phys);

    double Fx2 = weight_times_charge_over_dt * (x2_phys - xr_phys);
    double Fy2 = weight_times_charge_over_dt * (y2_phys - yr_phys);
    double Fz2 = weight_times_charge_over_dt * (z2_phys - zr_phys);

    // Compute cell volumes in the physical space at times t and t+dt: dx*dy*dz
    double V1 = (xgp(i1 +1) - xgp(i1)) * ((dim > 1) ? (ygp(j1 +1) - ygp(j1)) : 1.0) * ((dim > 2) ? (zgp(k1 +1) - zgp(k1)) : 1.0);
    double V2 = (xgp(i2 +1) - xgp(i2)) * ((dim > 1) ? (ygp(j2 +1) - ygp(j2)) : 1.0) * ((dim > 2) ? (zgp(k2 +1) - zgp(k2)) : 1.0);

    // Deposit the currents
    // Note: Perform atomic operations to avoid race conditions

    //************************************************************************************//
    // 1D simulation
    //************************************************************************************//
    if (dim == 1) {

        // Jx
        Kokkos::atomic_add(&Jx(i1, j1, k1), Fx1 / V1);
        Kokkos::atomic_add(&Jx(i2, j2, k2), Fx2 / V2);

        // Note: Jy and Jz are free of charge conservation in 1D

        // Fluxes at time t+dt/2
        double Fy_half = 0.5 * weight_times_charge_over_dt * (y2_phys - y1_phys);
        double Fz_half = 0.5 * weight_times_charge_over_dt * (z2_phys - z1_phys);

        // Compute the area weights
        double Wx1p = x1 / dx - i1;
        double Wx2p = x2 / dx - i2;

        // Half Jy, Jz at time t
        Kokkos::atomic_add(&Jy(i1  , j1, k1), Fy_half * (1.0 - Wx1p) / V1);
        Kokkos::atomic_add(&Jy(i1+1, j1, k1), Fy_half * Wx1p / V1);

        Kokkos::atomic_add(&Jz(i1  , j1, k1), Fz_half * (1.0 - Wx1p) / V1);
        Kokkos::atomic_add(&Jz(i1+1, j1, k1), Fz_half * Wx1p / V1);
        
        // and add Half Jy, Jz at time t+dt to get Jy, Jz at t+dt/2
        Kokkos::atomic_add(&Jy(i2  , j2, k2), Fy_half * (1.0 - Wx2p) / V2);
        Kokkos::atomic_add(&Jy(i2+1, j2, k2), Fy_half * Wx2p / V2);

        Kokkos::atomic_add(&Jz(i2  , j2, k2), Fz_half * (1.0 - Wx2p) / V2);
        Kokkos::atomic_add(&Jz(i2+1, j2, k2), Fz_half * Wx2p / V2);

        if (dump_divergences) {
            // rho at time t+dt
            Kokkos::atomic_add(&rho(i2  , j2, k2), charge * weight * (1.0 - Wx2p) / V2);
            Kokkos::atomic_add(&rho(i2+1, j2, k2), charge * weight * Wx2p / V2);
        }

    }

    //************************************************************************************//
    // 2D simulation
    //************************************************************************************//
    else if (dim == 2) {

        // Jx
        Kokkos::atomic_add(&Jx(i1, j1  , k1), Fx1 * (1.0 - Wy1) / V1);
        Kokkos::atomic_add(&Jx(i1, j1+1, k1), Fx1 * Wy1 / V1);
        Kokkos::atomic_add(&Jx(i2, j2  , k2), Fx2 * (1.0 - Wy2) / V2);
        Kokkos::atomic_add(&Jx(i2, j2+1, k2), Fx2 * Wy2 / V2);

        // Jy
        Kokkos::atomic_add(&Jy(i1  , j1, k1), Fy1 * (1.0 - Wx1) / V1);
        Kokkos::atomic_add(&Jy(i1+1, j1, k1), Fy1 * Wx1 / V1);
        Kokkos::atomic_add(&Jy(i2  , j2, k2), Fy2 * (1.0 - Wx2) / V2);
        Kokkos::atomic_add(&Jy(i2+1, j2, k2), Fy2 * Wx2 / V2);

        // Compute Jz using classical area weighting
        // Note: This component is free from charge conserving in 2D

        // Flux at time t+dt/2
        double Fz_half = 0.5 * weight_times_charge_over_dt * (z2_phys - z1_phys);

        // Compute the area weights
        double Wx1p = x1 / dx - i1;
        double Wy1p = y1 / dy - j1;
        double Wx2p = x2 / dx - i2;
        double Wy2p = y2 / dy - j2;

        // Half Jz at time t
        Kokkos::atomic_add(&Jz(i1  , j1  , k1), Fz_half * (1.0 - Wx1p) * (1.0 - Wy1p) / V1);
        Kokkos::atomic_add(&Jz(i1+1, j1  , k1), Fz_half * Wx1p * (1.0 - Wy1p) / V1);
        Kokkos::atomic_add(&Jz(i1  , j1+1, k1), Fz_half * (1.0 - Wx1p) * Wy1p / V1);
        Kokkos::atomic_add(&Jz(i1+1, j1+1, k1), Fz_half * Wx1p * Wy1p / V1);

        // and add Half Jz at time t+dt to get Jz at t+dt/2
        Kokkos::atomic_add(&Jz(i2  , j2  , k2), Fz_half * (1.0 - Wx2p) * (1.0 - Wy2p) / V2);
        Kokkos::atomic_add(&Jz(i2+1, j2  , k2), Fz_half * Wx2p * (1.0 - Wy2p) / V2);
        Kokkos::atomic_add(&Jz(i2  , j2+1, k2), Fz_half * (1.0 - Wx2p) * Wy2p / V2);
        Kokkos::atomic_add(&Jz(i2+1, j2+1, k2), Fz_half * Wx2p * Wy2p / V2);

        if (dump_divergences) {
            // rho at time t+dt
            Kokkos::atomic_add(&rho(i2  , j2  , k2), charge * weight * (1.0 - Wx2p) * (1.0 - Wy2p) / V2);
            Kokkos::atomic_add(&rho(i2+1, j2  , k2), charge * weight * Wx2p * (1.0 - Wy2p) / V2);
            Kokkos::atomic_add(&rho(i2  , j2+1, k2), charge * weight * (1.0 - Wx2p) * Wy2p / V2);
            Kokkos::atomic_add(&rho(i2+1, j2+1, k2), charge * weight * Wx2p * Wy2p / V2);
        }

    }

    //************************************************************************************//
    // 3D simulation
    //************************************************************************************//
    else if (dim == 3) {
        
        // Jx
        Kokkos::atomic_add(&Jx(i1, j1  , k1  ), Fx1 * (1.0 - Wy1) * (1.0 - Wz1) / V1);
        Kokkos::atomic_add(&Jx(i1, j1+1, k1  ), Fx1 * Wy1 * (1.0 - Wz1) / V1);
        Kokkos::atomic_add(&Jx(i1, j1  , k1+1), Fx1 * (1.0 - Wy1) * Wz1 / V1);
        Kokkos::atomic_add(&Jx(i1, j1+1, k1+1), Fx1 * Wy1 * Wz1 / V1);

        Kokkos::atomic_add(&Jx(i2, j2  , k2  ), Fx2 * (1.0 - Wy2) * (1.0 - Wz2) / V2);
        Kokkos::atomic_add(&Jx(i2, j2+1, k2  ), Fx2 * Wy2 * (1.0 - Wz2) / V2);
        Kokkos::atomic_add(&Jx(i2, j2  , k2+1), Fx2 * (1.0 - Wy2) * Wz2 / V2);
        Kokkos::atomic_add(&Jx(i2, j2+1, k2+1), Fx2 * Wy2 * Wz2 / V2);

        // Jy
        Kokkos::atomic_add(&Jy(i1  , j1,  k1  ), Fy1 * (1.0 - Wx1) * (1.0 - Wz1) / V1);
        Kokkos::atomic_add(&Jy(i1+1, j1,  k1  ), Fy1 * Wx1 * (1.0 - Wz1) / V1);
        Kokkos::atomic_add(&Jy(i1  , j1,  k1+1), Fy1 * (1.0 - Wx1) * Wz1 / V1);
        Kokkos::atomic_add(&Jy(i1+1, j1,  k1+1), Fy1 * Wx1 * Wz1 / V1);

        Kokkos::atomic_add(&Jy(i2  , j2,  k2  ), Fy2 * (1.0 - Wx2) * (1.0 - Wz2) / V2);
        Kokkos::atomic_add(&Jy(i2+1, j2,  k2  ), Fy2 * Wx2 * (1.0 - Wz2) / V2);
        Kokkos::atomic_add(&Jy(i2  , j2,  k2+1), Fy2 * (1.0 - Wx2) * Wz2 / V2);
        Kokkos::atomic_add(&Jy(i2+1, j2,  k2+1), Fy2 * Wx2 * Wz2 / V2);

        // Jz
        Kokkos::atomic_add(&Jz(i1  , j1  , k1), Fz1 * (1.0 - Wx1) * (1.0 - Wy1) / V1);
        Kokkos::atomic_add(&Jz(i1+1, j1  , k1), Fz1 * Wx1 * (1.0 - Wy1) / V1);
        Kokkos::atomic_add(&Jz(i1  , j1+1, k1), Fz1 * (1.0 - Wx1) * Wy1 / V1);
        Kokkos::atomic_add(&Jz(i1+1, j1+1, k1), Fz1 * Wx1 * Wy1 / V1);

        Kokkos::atomic_add(&Jz(i2  , j2  , k2), Fz2 * (1.0 - Wx2) * (1.0 - Wy2) / V2);
        Kokkos::atomic_add(&Jz(i2+1, j2  , k2), Fz2 * Wx2 * (1.0 - Wy2) / V2);
        Kokkos::atomic_add(&Jz(i2  , j2+1, k2), Fz2 * (1.0 - Wx2) * Wy2 / V2);
        Kokkos::atomic_add(&Jz(i2+1, j2+1, k2), Fz2 * Wx2 * Wy2 / V2);

        if (dump_divergences) {
            // Compute the area weights
            double Wx = x2 / dx - i2;
            double Wy = y2 / dy - j2;
            double Wz = z2 / dz - k2;
            
            // rho at time t+dt
            Kokkos::atomic_add(&rho(i2  , j2  , k2  ), charge * weight * (1.0 - Wx) * (1.0 - Wy) * (1.0 - Wz) / V2);
            Kokkos::atomic_add(&rho(i2+1, j2  , k2  ), charge * weight * Wx * (1.0 - Wy) * (1.0 - Wz) / V2);
            Kokkos::atomic_add(&rho(i2  , j2+1, k2  ), charge * weight * (1.0 - Wx) * Wy * (1.0 - Wz) / V2);
            Kokkos::atomic_add(&rho(i2+1, j2+1, k2  ), charge * weight * Wx * Wy * (1.0 - Wz) / V2);
            Kokkos::atomic_add(&rho(i2  , j2  , k2+1), charge * weight * (1.0 - Wx) * (1.0 - Wy) * Wz / V2);
            Kokkos::atomic_add(&rho(i2+1, j2  , k2+1), charge * weight * Wx * (1.0 - Wy) * Wz / V2);
            Kokkos::atomic_add(&rho(i2  , j2+1, k2+1), charge * weight * (1.0 - Wx) * Wy * Wz / V2);
            Kokkos::atomic_add(&rho(i2+1, j2+1, k2+1), charge * weight * Wx * Wy * Wz / V2);
        }
    }

}

} // end namespace Deposition