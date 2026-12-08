//************************************************************************************//
// Zeltron++: A particle-in-cell code to explore relativistic plasma astrophysics
// Copyright (C) 2024 Benoit Cerutti (IPAG/CNRS) and contributors (see AUTHORS file)
// Licensed under CeCILL 2.1 License, see LICENSE for more information
//************************************************************************************//

/**
 * @file pusher.hpp
 * @brief This file contains the pushers to update the particle position and momentum.
 * @note If your favorite pusher is not implemented here, add it here and call it in the Particles class.
 */

#pragma once

#include "zeltron.hpp"

namespace Pusher
{

constexpr double small_dx = 1e-6; // small number for computing derivatives along the x-direction
constexpr double small_dy = 1e-6; // small number for computing derivatives along the y-direction
constexpr double small_dz = 1e-6; // small number for computing derivatives along the z-direction
constexpr int number_iteration = 10; // number of iterations for the implicit midpoint coordinate pusher

/**
 * @brief Applies the celebrated and beloved Boris pusher (e.g., Birdsall & Langdon 1985) to a single particle.
 * @param particle Array containing the particle position and momentum
 * @param particle_fields Array containing the electromagnetic fields interpolated at the particle position
 * @param qdt_over_2mc Charge-to-mass ratio times dt/2c
 */
KOKKOS_INLINE_FUNCTION
static void boris(double *particle, double *particle_fields, double qdt_over_2mc)
{
    
    // Extract the particle momentum
    double &ux = particle[3];
    double &uy = particle[4];
    double &uz = particle[5];

    // Extract the fields and multiply by (q*dt/2*m*c)
    double Exp = qdt_over_2mc * particle_fields[0];
    double Eyp = qdt_over_2mc * particle_fields[1];
    double Ezp = qdt_over_2mc * particle_fields[2];
    double Bxp = qdt_over_2mc * particle_fields[3];
    double Byp = qdt_over_2mc * particle_fields[4];
    double Bzp = qdt_over_2mc * particle_fields[5];

    // Computation of u^minus = u^(n-1/2) + (q*dt/2*m*c) *E^n (i.e., "first half-acceleration")
    double u_minus_x = ux + Exp ;
    double u_minus_y = uy + Eyp ;
    double u_minus_z = uz + Ezp ;

    // Computation of the corresponding Lorentz factor
    double gam_m = Kokkos::sqrt(1.0 + u_minus_x * u_minus_x + u_minus_y * u_minus_y + u_minus_z * u_minus_z);

    //--------------------------------------------------------------------------------//
    // Computation of u^prime = u^minus + (u^minus × t^n)
    double tx = Bxp / gam_m;
    double ty = Byp / gam_m;
    double tz = Bzp / gam_m;
    double t2 = tx * tx + ty * ty + tz * tz;

    double u_prime_x = u_minus_x + (u_minus_y * tz - u_minus_z * ty);
    double u_prime_y = u_minus_y + (u_minus_z * tx - u_minus_x * tz);
    double u_prime_z = u_minus_z + (u_minus_x * ty - u_minus_y * tx);

    //--------------------------------------------------------------------------------//
    // Computation of u^(n+1/2) = u^minus + (u^prime × s) + (q*dt/2*m*c) *E^n (i.e., "rotation & second half-acceleration")
    double sx = 2.0 * tx / (1.0 + t2);
    double sy = 2.0 * ty / (1.0 + t2);
    double sz = 2.0 * tz / (1.0 + t2);

    // Update the particle velocity: u^{n-1/2} -> u^{n+1/2}
    ux = u_minus_x + (u_prime_y * sz - u_prime_z * sy) + Exp ;
    uy = u_minus_y + (u_prime_z * sx - u_prime_x * sz) + Eyp ;
    uz = u_minus_z + (u_prime_x * sy - u_prime_y * sx) + Ezp ;

}

/**
 * @brief Applies the radiation-reaction force following Tamburini et al., NJPh 12, 123005 (2010)
 * @note Use the Landau-Lifshitz formulation. Valid in the classical regime
 * @param particle    Array containing the particle position and momentum at time t^{n+1/2}
 * @param particle_t1 Array containing the particle position and momentum at time t^{n-1/2}
 * @param particle_fields Array containing the electromagnetic fields interpolated at the particle position at time t^n
 * @param norm_rad_dt Normalization factor for the radiation-reaction force times the time step: norm_rad_dt = 2/3 ri^2 / (mass * c) * dt, where ri is the classical radius of the particle
 */
KOKKOS_INLINE_FUNCTION
static void radiation_reaction(double *particle, double *particle_t1, double *particle_fields, double norm_rad_dt)
{

    if (norm_rad_dt != 0.0) { // i.e., radiation reaction ENABLED

    // Extract the particle momentum
    double &ux    = particle[3];
    double &uy    = particle[4];
    double &uz    = particle[5];

    // Extract the fields
    double Exp = particle_fields[0];
    double Eyp = particle_fields[1];
    double Ezp = particle_fields[2];
    double Bxp = particle_fields[3];
    double Byp = particle_fields[4];
    double Bzp = particle_fields[5];

    // Compute u^{n} = 0.5 * (u^{n+1/2} + u^{n-1/2})
    double uxt = 0.5 * (particle[3] + particle_t1[3]);
    double uyt = 0.5 * (particle[4] + particle_t1[4]);
    double uzt = 0.5 * (particle[5] + particle_t1[5]);

    // Compute the Lorentz factor at time t^{n}
    double gam_m = Kokkos::sqrt(1.0 + uxt * uxt + uyt * uyt + uzt * uzt);

    // Compute u.E at time t^{n}
    double udotE = uxt * Exp + uyt * Eyp + uzt * Ezp;

    // gamma * Lorentz force: gF^{n} = gamma * E + u × B
    double gFx = gam_m * Exp + (uyt * Bzp - uzt * Byp);
    double gFy = gam_m * Eyp + (uzt * Bxp - uxt * Bzp);
    double gFz = gam_m * Ezp + (uxt * Byp - uyt * Bxp);

    // Total radiative power losses at time t^{n}
    double Psyn = (gFx * gFx + gFy * gFy + gFz * gFz) - udotE * udotE;

    // 3-components of the non-relativistic part of the radiation reaction force: g = (gF × B + udotE * E) / gamma
    double gradx = ((gFy * Bzp - gFz * Byp) + udotE * Exp) / gam_m;
    double grady = ((gFz * Bxp - gFx * Bzp) + udotE * Eyp) / gam_m;
    double gradz = ((gFx * Byp - gFy * Bxp) + udotE * Ezp) / gam_m;

    // Update the particle momentum with the radiation reaction force
    ux += norm_rad_dt * (gradx - Psyn * uxt / gam_m);
    uy += norm_rad_dt * (grady - Psyn * uyt / gam_m);
    uz += norm_rad_dt * (gradz - Psyn * uzt / gam_m);

    }

}

/**
 * @brief Updates the particle position x^{n} -> x^{n+1}
 * @param particle Array containing the particle position and momentum
 * @param dt Time step
 */
KOKKOS_INLINE_FUNCTION
static void position(double *particle, double dt)
{
    
    // Extract the particle position and momentum
    double &xpart = particle[0];
    double &ypart = particle[1];
    double &zpart = particle[2];
    double &ux    = particle[3];
    double &uy    = particle[4];
    double &uz    = particle[5];

    // Compute particle Lorentz factor at t^{n+1/2}
    double gam_m = Kokkos::sqrt(1.0 + ux * ux + uy * uy + uz * uz);

    // Update the particle position: x^{n} -> x^{n+1} = x^{n} + c*dt*u^{n}/gamma^{n}
    xpart += ux * constants::c * dt / gam_m;
    ypart += uy * constants::c * dt / gam_m;
    zpart += uz * constants::c * dt / gam_m;

}

/**
 * @brief Coordinate push in GRPIC using the implicit midpoint method
 * @param particle Array containing the particle position and momentum
 * @param a Black hole spin
 * @param dt Time step
 * @param dim Simulation dimension
 * @param coordinates Coordinate system
 */
KOKKOS_INLINE_FUNCTION
static void coordinate_push(double *particle, double a, double dt, int dim, Metric::CoordSystem coordinates)
{

    // Set the initial particle position x^i and momentum u_i
    double &x0  = particle[0];
    double &y0  = particle[1];
    double &z0  = particle[2];
    double &ux0 = particle[3];
    double &uy0 = particle[4];
    double &uz0 = particle[5];

    // Define and initialize final particle position and momentum
    double x1  = x0;
    double y1  = y0;
    double z1  = z0;
    double ux1 = ux0;
    double uy1 = uy0;
    double uz1 = uz0;

    // Define midpoint particle position and momentum
    double xm, ym, zm, uxm, uym, uzm;

    // Iteratively solve for the midpoint position and momentum using the implicit midpoint method
    for (int iter = 0; iter < number_iteration; ++iter) {

        // compute midpoint position and momentum
        xm  = 0.5 * (x0 + x1);
        ym  = 0.5 * (y0 + y1);
        zm  = 0.5 * (z0 + z1);
        uxm = 0.5 * (ux0 + ux1);
        uym = 0.5 * (uy0 + uy1);
        uzm = 0.5 * (uz0 + uz1);

        // Compute the metric elements at the midpoint position
        auto mm  = Metric::get_metric_elements(coordinates, xm, ym, zm, a);
        auto mxp = Metric::get_metric_elements(coordinates, xm + small_dx, ym, zm, a);
        auto mxm = Metric::get_metric_elements(coordinates, xm - small_dx, ym, zm, a);
        auto myp = Metric::get_metric_elements(coordinates, xm, ym + small_dy, zm, a);
        auto mym = Metric::get_metric_elements(coordinates, xm, ym - small_dy, zm, a);
        auto mzp = Metric::get_metric_elements(coordinates, xm, ym, zm + small_dz, a);
        auto mzm = Metric::get_metric_elements(coordinates, xm, ym, zm - small_dz, a);

        // Compute u^i = h^ij * u_j
        double uxm_up = mm.hxx_inv * uxm + mm.hxy_inv * uym + mm.hxz_inv * uzm;
        double uym_up = mm.hxy_inv * uxm + mm.hyy_inv * uym + mm.hyz_inv * uzm;
        double uzm_up = mm.hxz_inv * uxm + mm.hyz_inv * uym + mm.hzz_inv * uzm;

        // Compute particle Lorentz factor and its inverse at the midpoint position
        double gam_m = Kokkos::sqrt(1.0 + uxm_up * uxm + uym_up * uym + uzm_up * uzm);
        double inv_gam_m = 1.0 / gam_m;

        // compute gamma * d(alpha)/dx^i at the midpoint position
        double gam_dalpha_dx =             gam_m * (mxp.alpha - mxm.alpha) / (2.0 * small_dx);
        double gam_dalpha_dy = (dim > 1) ? gam_m * (myp.alpha - mym.alpha) / (2.0 * small_dy) : 0.0;
        double gam_dalpha_dz = (dim > 2) ? gam_m * (mzp.alpha - mzm.alpha) / (2.0 * small_dz) : 0.0;

        // compute u_j * d(beta^j)/dx^i at the midpoint position
        double u_dbeta_dx =             (uxm * (mxp.beta_x - mxm.beta_x) 
                                       + uym * (mxp.beta_y - mxm.beta_y) 
                                       + uzm * (mxp.beta_z - mxm.beta_z)) / (2.0 * small_dx);

        double u_dbeta_dy = (dim > 1) ? (uxm * (myp.beta_x - mym.beta_x) 
                                       + uym * (myp.beta_y - mym.beta_y) 
                                       + uzm * (myp.beta_z - mym.beta_z)) / (2.0 * small_dy) : 0.0;

        double u_dbeta_dz = (dim > 2) ? (uxm * (mzp.beta_x - mzm.beta_x)
                                       + uym * (mzp.beta_y - mzm.beta_y)
                                       + uzm * (mzp.beta_z - mzm.beta_z)) / (2.0 * small_dz) : 0.0;

        // Compute d(h^lm)/dx^i u_l u_m at the midpoint position
        double dhlm_dx_ul_um =        (uxm * uxm * (mxp.hxx_inv - mxm.hxx_inv)
                                     + uym * uym * (mxp.hyy_inv - mxm.hyy_inv)
                                     + uzm * uzm * (mxp.hzz_inv - mxm.hzz_inv)
                               + 2.0 * uxm * uym * (mxp.hxy_inv - mxm.hxy_inv)
                               + 2.0 * uxm * uzm * (mxp.hxz_inv - mxm.hxz_inv)
                               + 2.0 * uym * uzm * (mxp.hyz_inv - mxm.hyz_inv)) / (2.0 * small_dx);

        double dhlm_dy_ul_um = (dim > 1) ? (uxm * uxm * (myp.hxx_inv - mym.hxx_inv)
                                          + uym * uym * (myp.hyy_inv - mym.hyy_inv)
                                          + uzm * uzm * (myp.hzz_inv - mym.hzz_inv)
                                    + 2.0 * uxm * uym * (myp.hxy_inv - mym.hxy_inv)
                                    + 2.0 * uxm * uzm * (myp.hxz_inv - mym.hxz_inv)
                                    + 2.0 * uym * uzm * (myp.hyz_inv - mym.hyz_inv)) / (2.0 * small_dy) : 0.0;

        double dhlm_dz_ul_um = (dim > 2) ? (uxm * uxm * (mzp.hxx_inv - mzm.hxx_inv)
                                          + uym * uym * (mzp.hyy_inv - mzm.hyy_inv)
                                          + uzm * uzm * (mzp.hzz_inv - mzm.hzz_inv)
                                    + 2.0 * uxm * uym * (mzp.hxy_inv - mzm.hxy_inv)
                                    + 2.0 * uxm * uzm * (mzp.hxz_inv - mzm.hxz_inv)
                                    + 2.0 * uym * uzm * (mzp.hyz_inv - mzm.hyz_inv)) / (2.0 * small_dz) : 0.0;

        // Update the particle position
        x1 = x0 + dt * (mm.alpha * inv_gam_m * uxm_up - mm.beta_x);
        y1 = y0 + dt * (mm.alpha * inv_gam_m * uym_up - mm.beta_y);
        z1 = z0 + dt * (mm.alpha * inv_gam_m * uzm_up - mm.beta_z);

        // Update the particle momentum
        ux1 = ux0 + dt * ( - gam_dalpha_dx + u_dbeta_dx - 0.5 * mm.alpha * inv_gam_m * dhlm_dx_ul_um);
        uy1 = uy0 + dt * ( - gam_dalpha_dy + u_dbeta_dy - 0.5 * mm.alpha * inv_gam_m * dhlm_dy_ul_um);
        uz1 = uz0 + dt * ( - gam_dalpha_dz + u_dbeta_dz - 0.5 * mm.alpha * inv_gam_m * dhlm_dz_ul_um);

    } // end for loop over iterations

    // Update the particle position and momentum
    x0  = x1;
    y0  = y1;
    z0  = z1;
    ux0 = ux1;
    uy0 = uy1;
    uz0 = uz1;

}

} // end namespace Pusher