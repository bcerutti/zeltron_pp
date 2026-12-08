//************************************************************************************//
// Zeltron++: A particle-in-cell code to explore relativistic plasma astrophysics
// Copyright (C) 2024 Benoit Cerutti (IPAG/CNRS) and contributors (see AUTHORS file)
// Licensed under CeCILL 2.1 License, see LICENSE for more information
//************************************************************************************//

/**
 * @file distributions.hpp
 * @brief Defines the Distributions class for generating various particle distributions, including:
 * - uniform spatial distribution
 * - cold beam velocity distribution
 * - isotropic Maxwell-Juttner momentum distribution
 * - drifting Maxwell-Juttner momentum distribution
 * - and more... add your favourite distribution here!
 */

#pragma once

#include "zeltron.hpp"
#include "mpi/mpi.hpp"
#include "grid/grid.hpp"

class Distributions
{

    public:

    // Constructor
    Distributions(const Grid *mygrid, Mpi *mpi, int species_index = 0);

    // Generates a uniform spatial distribution
    void spatial_uniform(ZeltronParticleArray<double> &particles, int &m_NP, const double n0, const int m_PPC,
                         const double xinj_min, const double xinj_max,
                         const double yinj_min, const double yinj_max,
                         const double zinj_min, const double zinj_max,
                         double spin = 0.0);

    // Remove all the particles located within the injection layer
    void clean_injection(ZeltronParticleArray<double> &particles, int &m_NP,
                         const double xinj_min, const double xinj_max,
                         const double yinj_min, const double yinj_max,
                         const double zinj_min, const double zinj_max);
    
    // Generates a cold beam velocity distribution
    void cold_beam(ZeltronParticleArray<double> &particles, const int m_NP, const double u0x, const double u0y, const double u0z);

    // Generates a (isotropic) Maxwell-Juttner momentum distribution
    void maxwell_juttner(ZeltronParticleArray<double> &particles, const int m_NP);

    // Generates a drifting Maxwell-Juttner momentum distribution
    void drifting_maxwell_juttner(ZeltronParticleArray<double> &particles, const int m_NP, const int direction);

    // Initializes the Maxwell-Juttner distribution
    void initialize_maxwell_juttner(const double theta);

    // Initializes a relativistic DRIFTING Maxwell-Juttner distribution following Swisdak, PoP 20, 062110 (2013)
    void initialize_drifting_maxwellian(const double theta, const double u_drift);

    // Computes the CUMULATIVE distribution function
    void compute_cumulative(const ZeltronArray1D<double> m_udist, const ZeltronArray1D<double> m_distribution, ZeltronArray1D<double> &m_cumulative);

    /**
     * @brief Sample a 1D distribution function
     * @param ran Random number between 0 and 1
     * @param m_udist Array of momentum values
     * @param m_cumulative 1D cumulative distribution function values
     * @return Sampled momentum value
     */
    KOKKOS_INLINE_FUNCTION
    static double sample_distribution1D(const double ran, const ZeltronArray1D<double> &m_udist, const ZeltronArray1D<double> &m_cumulative)
    {

        double upart = 0.0;

        for (int m = 0; m < m_udist.extent(0) - 1; m++) {

            double u1 = m_udist(m);
            double u2 = m_udist(m+1);
            
            double F1 = m_cumulative(m);
            double F2 = m_cumulative(m+1);

            if (ran < F2) {
                // Linear interpolation
                upart = u1 + (u2 - u1) * (ran - F1) / (F2 - F1);
                break;
            }
        }

        return upart;

    }

    /**
     * @brief Sample a 2D distribution function
     * @param ran Random number between 0 and 1
     * @param up0 Sampled value of the first variable (e.g., parallel momentum)
     * @param m_up Array of the first variable values (e.g., parallel momentum grid points)
     * @param m_us Array of the second variable values (e.g., auxiliary momentum grid points)
     * @param m_cumulative2D 2D cumulative distribution function values
     * @return Sampled value of the second variable (e.g., auxiliary momentum)
     */
    KOKKOS_INLINE_FUNCTION
    static double sample_distribution2D(const double ran, const double up0, const ZeltronArray1D<double> &m_up, const ZeltronArray1D<double> &m_us, const ZeltronArray2D<double> &m_cumulative2D)
    {

        // Find the first index i
        int i = int ( (up0 - m_up(0)) / (m_up(1) - m_up(0)) ); // assuming uniform spacing

        double us0 = 0.0;

        // Find the second index j such that F(i,j) < ran < F(i,j+1)
        for (int j = 0; j < m_us.extent(0) - 1; j++) {

            double u1 = m_us(j);
            double u2 = m_us(j+1);
            
            double F11 = m_cumulative2D(i,j);
            double F12 = m_cumulative2D(i,j+1);

            // Bilinear interpolation of the cumulative distribution

            if (ran < F12) {
                
                double F21 = m_cumulative2D(i+1,j);
                double F22 = m_cumulative2D(i+1,j+1);

                // Bilinear interpolation
                double fi = (up0 - m_up(i)) / (m_up(i+1) - m_up(i));
                double fj = (ran - (1.0 - fi) * F11 - fi * F21) / ( (1.0 - fi) * (F12 - F11) + fi * (F22 - F21) );

                us0 = u1 + (u2 - u1) * fj;

                break;
                
            }

        }

        return us0;
        
    }

    // Destructor
    ~Distributions();
    
    // Grid points for the distribution functions
    // *Do not change this value unless you know what you are doing!*
    int Ndist = 1000;

    // Dimensionless momentum array
    ZeltronArray1D<double> udist;
    
    // Cumulative particle momentum distribution function
    ZeltronArray1D<double> cumulative_distribution;

    // Particle momentum distribution function
    ZeltronArray1D<double> momentum_distribution;

    //--------------------------------------------------------------------------------//
    // Drifting Maxwell-Juttner distribution (Swisdak 2013)
    //--------------------------------------------------------------------------------//
    // Parallel momentum array
    ZeltronArray1D<double> udist_parallel;
    
    // Auxiliary momentum array u_s = u_perp / sqrt(1 + u_parallel^2)
    ZeltronArray1D<double> udist_s;

    // Parallel momentum distribution function
    ZeltronArray1D<double> momentum_distribution_parallel;

    // Cumulative parallel momentum distribution function
    ZeltronArray1D<double> cumulative_distribution_parallel;

    // Auxiliary momentum distribution function
    ZeltronArray2D<double> momentum_distribution_s;

    // Cumulative auxiliary momentum distribution function
    ZeltronArray2D<double> cumulative_distribution_s;

    private:

    // Grid
    const Grid *m_grid;

    // MPI
    Mpi *m_mpi;

    // Random pool for the random number generator
    Kokkos::Random_XorShift64_Pool<> m_rand_pool;

};
