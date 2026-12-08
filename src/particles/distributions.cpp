//************************************************************************************//
// Zeltron++: A particle-in-cell code to explore relativistic plasma astrophysics
// Copyright (C) 2024 Benoit Cerutti (IPAG/CNRS) and contributors (see AUTHORS file)
// Licensed under CeCILL 2.1 License, see LICENSE for more information
//************************************************************************************//

#include "particles/distributions.hpp"

using namespace constants;

//************************************************************************************//
// The constructor
//************************************************************************************//
Distributions::Distributions(const Grid *mygrid, Mpi *mpi, int species_index) : m_grid(mygrid), m_mpi(mpi)
{

    // Initialize the random pool for random number generation
    // seed_offset differentiates instances used for different species
    this->m_rand_pool = generate_random_pool(mpi->prank + 1000 * species_index, params.seed);

    // Allocate dimensionless momentum array
    this->udist = ZeltronArray1D<double>("udist", this->Ndist+1);

    // Allocate the cumulative particle momentum distribution function
    this->cumulative_distribution = ZeltronArray1D<double>("cumulative_distribution", this->Ndist+1);

    // Allocate the particle momentum distribution function
    this->momentum_distribution = ZeltronArray1D<double>("momentum_distribution", this->Ndist+1);

    //--------------------------------------------------------------------------------//
    // Drifting Maxwellian
    //--------------------------------------------------------------------------------//
    // Allocate the parallel and auxiliary momentum arrays
    this->udist_parallel = ZeltronArray1D<double>("udist_parallel", this->Ndist+1);
    this->udist_s        = ZeltronArray1D<double>("udist_s", this->Ndist+1);

    // Allocate the momentum distributions
    this->momentum_distribution_parallel = ZeltronArray1D<double>("momentum_distribution_parallel", this->Ndist+1);
    this->momentum_distribution_s        = ZeltronArray2D<double>("momentum_distribution_s"       , this->Ndist+1, this->Ndist+1);

    // Allocate the corresponding cumulative distributions
    this->cumulative_distribution_parallel = ZeltronArray1D<double>("cumulative_distribution_parallel", this->Ndist+1);
    this->cumulative_distribution_s        = ZeltronArray2D<double>("cumulative_distribution_s"       , this->Ndist+1, this->Ndist+1);

}

//************************************************************************************//
// Generates a uniform spatial distribution
//************************************************************************************//
void Distributions::spatial_uniform(ZeltronParticleArray<double> &particles, int &m_NP, const double n0, const int m_PPC,
                                    const double xinj_min, const double xinj_max,
                                    const double yinj_min, const double yinj_max,
                                    const double zinj_min, const double zinj_max,
                                    double spin)
{

    // Load the simulation coordinates
    auto coordinates = Metric::get_coordinates(params.coordinates);

    // Get grid types
    auto grid_type_x = Spacing::get_grid_type(params.grid_x);
    auto grid_type_y = Spacing::get_grid_type(params.grid_y);
    auto grid_type_z = Spacing::get_grid_type(params.grid_z);

    // Load the simulation dimension
    int dim = m_mpi->dim;

    // Load MPI local grid sizes
    int NCXp = m_mpi->NCXp;
    int NCYp = m_mpi->NCYp;
    int NCZp = m_mpi->NCZp;

    // Load the grid arrays
    // Device
    auto xgp = m_grid->xgp;
    auto ygp = m_grid->ygp;
    auto zgp = m_grid->zgp;
    // Host
    auto xgp_host = m_grid->xgp_host;
    auto ygp_host = m_grid->ygp_host;
    auto zgp_host = m_grid->zgp_host;

    // Get cell size
    double dx = m_grid->get_dx();
    double dy = m_grid->get_dy();
    double dz = m_grid->get_dz();

    // Local spatial injection boundaries
    double xinj_min_loc = Kokkos::max(xgp_host(1), Kokkos::min(xinj_min, xgp_host(NCXp + 1)));
    double xinj_max_loc = Kokkos::max(xgp_host(1), Kokkos::min(xinj_max, xgp_host(NCXp + 1)));
    double yinj_min_loc = Kokkos::max(ygp_host(1), Kokkos::min(yinj_min, ygp_host(NCYp + 1)));
    double yinj_max_loc = Kokkos::max(ygp_host(1), Kokkos::min(yinj_max, ygp_host(NCYp + 1)));
    double zinj_min_loc = Kokkos::max(zgp_host(1), Kokkos::min(zinj_min, zgp_host(NCZp + 1)));
    double zinj_max_loc = Kokkos::max(zgp_host(1), Kokkos::min(zinj_max, zgp_host(NCZp + 1)));

    // Check dimensions
    if (dim == 1) {
        yinj_min_loc = yinj_min;
        yinj_max_loc = yinj_max;
        zinj_min_loc = zinj_min;
        zinj_max_loc = zinj_max;
    }
    else if (dim == 2) {
        zinj_min_loc = zinj_min;
        zinj_max_loc = zinj_max;
    }

    // Compute the size of the injection region
    double length_xinj = Spacing::length(xinj_min_loc, xinj_max_loc, 1.0, grid_type_x);
    double length_yinj = Spacing::length(yinj_min_loc, yinj_max_loc, 1.0, grid_type_y);
    double length_zinj = Spacing::length(zinj_min_loc, zinj_max_loc, 1.0, grid_type_z);
    double Vinj = length_xinj * length_yinj * length_zinj;

    // Infer the total number of particles to be injected in the local domain
    int Ninj = int(Vinj / (dx * dy * dz) * m_PPC);

    // Call the random pool
    auto rand_pool = this->m_rand_pool;

    zeltron_for("gen_spatial_uniform", 0, Ninj, KOKKOS_LAMBDA(int i) {

        // Generate a random number
        auto rand_gen = rand_pool.get_state();

        // Positions
        particles(i, 0) = Spacing::position(xinj_min_loc, length_xinj, rand_gen.drand(), grid_type_x);
        particles(i, 1) = Spacing::position(yinj_min_loc, length_yinj, rand_gen.drand(), grid_type_y);
        particles(i, 2) = Spacing::position(zinj_min_loc, length_zinj, rand_gen.drand(), grid_type_z);

        // Initialize the particle momentums to zero
        particles(i, 3) = 0.0;
        particles(i, 4) = 0.0;
        particles(i, 5) = 0.0;

        // Get the cell indices from the particle position
        int ix =             Spacing::get_cell_index(particles(i, 0), xgp(0), dx, grid_type_x);
        int iy = (dim > 1) ? Spacing::get_cell_index(particles(i, 1), ygp(0), dy, grid_type_y) : 0;
        int iz = (dim > 2) ? Spacing::get_cell_index(particles(i, 2), zgp(0), dz, grid_type_z) : 0;

        // Compute the cell volume
        double dV = Metric::cell_volume(coordinates, xgp(ix), xgp(ix+1), ygp(iy), ygp(iy+1), zgp(iz), zgp(iz+1), dim, spin);

        // Initialize the particle weight
        particles(i, 6) = n0 * dV / m_PPC;

        // Initialize the particle tag to zero
        // This will be set later in the tracker
        particles(i, 7) = 0.0;

        rand_pool.free_state(rand_gen);
            
    });

    // Update the total number of active particles
    m_NP = Ninj;

}

//************************************************************************************//
// Remove all the particles located within the injection layer
//************************************************************************************//
void Distributions::clean_injection(ZeltronParticleArray<double> &particles, int &m_NP,
                                    const double xinj_min, const double xinj_max,
                                    const double yinj_min, const double yinj_max,
                                    const double zinj_min, const double zinj_max)
{

    zeltron_for("clean_injection_layer", 0, m_NP, KOKKOS_LAMBDA(int i) {

        double xpart = particles(i,0);
        double ypart = particles(i,1);
        double zpart = particles(i,2);

        // If within the injection zone, then set the particle weight to zero
        if (xpart >= xinj_min && xpart <= xinj_max &&
            ypart >= yinj_min && ypart <= yinj_max &&
            zpart >= zinj_min && zpart <= zinj_max) {
                particles(i,6) = 0.0;
        }

    });

}

//************************************************************************************//
/**
 * @brief Generates a cold beam velocity distribution
 * @param u0x, u0y, u0z: Components of the 4-velocity (in units of c)
 */
//************************************************************************************//
void Distributions::cold_beam(ZeltronParticleArray<double> &particles, const int m_NP, const double u0x, const double u0y, const double u0z)
{

    // Set the particle momenta
    zeltron_for("gen_cold_beam", 0, m_NP, KOKKOS_LAMBDA(int i) {
        particles(i, 3) = u0x;
        particles(i, 4) = u0y;
        particles(i, 5) = u0z;
    });

}

//************************************************************************************//
// Generates a (isotropic) Maxwell-Juttner momentum distribution
//************************************************************************************//
void Distributions::maxwell_juttner(ZeltronParticleArray<double> &particles, const int m_NP)
{

    // Call the random pool
    auto rand_pool = this->m_rand_pool;

    // Call the cumulative distribution
    auto udist                   = this->udist;
    auto cumulative_distribution = this->cumulative_distribution;

    // Load the distribution
    zeltron_for("gen_maxwell_juttner", 0, m_NP, KOKKOS_LAMBDA(int i) {

        // Generate a random number
        auto rand_gen = rand_pool.get_state();

        // Sample the particle momentum distribution function
        double upart = Distributions::sample_distribution1D(rand_gen.drand(), udist, cumulative_distribution);
        upart = std::pow(10.0, upart); // Convert back from log space

        // Define isotropic angular distribution
        double phi0 = 2.0 * pi * rand_gen.drand();
        double cth0 = 2.0 * rand_gen.drand() - 1.0;

        // Momenta
        particles(i, 3) = upart * Kokkos::sqrt(1.0 - cth0 * cth0) * std::cos(phi0);
        particles(i, 4) = upart * Kokkos::sqrt(1.0 - cth0 * cth0) * std::sin(phi0);
        particles(i, 5) = upart * cth0;

        rand_pool.free_state(rand_gen);
            
        });

}

//************************************************************************************//
/**
 * @brief Generates a drifting Maxwell-Juttner momentum distribution following Swisdak, PoP 20, 062110 (2013)
 * @param direction: 0 = along x, 1 = along y, 2 = along z
 */
//************************************************************************************//
void Distributions::drifting_maxwell_juttner(ZeltronParticleArray<double> &particles, const int m_NP, const int direction)
{

    // Call the random pool
    auto rand_pool = this->m_rand_pool;

    // Call the cumulative distributions
    auto udist_parallel                   = this->udist_parallel;
    auto cumulative_distribution_parallel = this->cumulative_distribution_parallel;
    auto udist_s                          = this->udist_s;
    auto cumulative_distribution_s        = this->cumulative_distribution_s;

    // Load the distribution
    zeltron_for("gen_drifting_maxwell_juttner", 0, m_NP, KOKKOS_LAMBDA(int i) {

        // Generate a random number
        auto rand_gen = rand_pool.get_state();

        // Generate the parallel momentum
        double upara = Distributions::sample_distribution1D(rand_gen.drand(), udist_parallel, cumulative_distribution_parallel);
        
        // Generate the auxiliary momentum
        double us = Distributions::sample_distribution2D(rand_gen.drand(), upara, udist_parallel, udist_s, cumulative_distribution_s);

        // Compute the perpendicular momentum
        double uperp = us * Kokkos::sqrt(1.0 + upara * upara);

        // Define isotropic angular distribution
        double phi0 = 2.0 * pi * rand_gen.drand();

        // Momenta
        if (direction == 0) { // Drift along x
            particles(i, 3) = upara;
            particles(i, 4) = uperp * std::cos(phi0);
            particles(i, 5) = uperp * std::sin(phi0);
        }
        else if (direction == 1) { // Drift along y
            particles(i, 3) = uperp * std::cos(phi0);
            particles(i, 4) = upara;
            particles(i, 5) = uperp * std::sin(phi0);
        }
        else if (direction == 2) { // Drift along z
            particles(i, 3) = uperp * std::cos(phi0);
            particles(i, 4) = uperp * std::sin(phi0);
            particles(i, 5) = upara;
        }
        else { // Default: Drift along x
            particles(i, 3) = upara;
            particles(i, 4) = uperp * std::cos(phi0);
            particles(i, 5) = uperp * std::sin(phi0);
        }

        rand_pool.free_state(rand_gen);
            
        });

}

//************************************************************************************//
// Initialize the Maxwell-Juttner distribution
//************************************************************************************//
void Distributions::initialize_maxwell_juttner(const double theta)
{

    // Call the arrays
    auto udist                   = this->udist;
    auto Ndist                   = this->Ndist;
    auto momentum_distribution   = this->momentum_distribution;
    auto cumulative_distribution = this->cumulative_distribution;

    // Define bounds for the dimensionless momentum array
    double ud_min = 0.01  * theta;
    double ud_max = 100.0 * theta;

    // Generate the dimensionless momentum array (log-spaced)
    zeltron_for("generate_udist", 0, Ndist + 1, KOKKOS_LAMBDA(int i) {
        udist(i) = std::log10(ud_min) + i * (std::log10(ud_max) - std::log10(ud_min)) / Ndist;
    });

    // Compute the Maxwell-Juttner distribution function
    zeltron_for("compute_maxwell_juttner", 0, Ndist + 1, KOKKOS_LAMBDA(int i) {
        
        double ud = std::pow(10.0, udist(i));

        // Maxwell-Juttner distribution function * ud because of the log spacing
        momentum_distribution(i) = ud * (ud * ud * std::exp(-(Kokkos::sqrt(1.0 + ud * ud) - 1.0) / theta));

    });

    // Compute the cumulative particle momentum distribution function
    this->compute_cumulative(udist, momentum_distribution, cumulative_distribution);

}

//************************************************************************************//
// Initialize a relativistic DRIFTING Maxwell-Juttner distribution following Swisdak, PoP 20, 062110 (2013)
//************************************************************************************//
void Distributions::initialize_drifting_maxwellian(const double theta, const double u_drift)
{
    
    // Call the arrays
    auto udist_parallel                   = this->udist_parallel;
    auto udist_s                          = this->udist_s;
    auto Ndist                            = this->Ndist;
    auto momentum_distribution_parallel   = this->momentum_distribution_parallel;
    auto cumulative_distribution_parallel = this->cumulative_distribution_parallel;
    auto momentum_distribution_s          = this->momentum_distribution_s;
    auto cumulative_distribution_s        = this->cumulative_distribution_s;

    // Drift Lorentz factor
    double gam_drift = Kokkos::sqrt( 1.0 + u_drift * u_drift );

    //--------------------------------------------------------------------------------//
    // Begin with the cumulative distribution of the parallel momentum udist_parallel
    //--------------------------------------------------------------------------------//

    // Distribution peaks at
    double up_maxi = u_drift * (theta + Kokkos::sqrt( 1.0 + u_drift * u_drift * theta * theta / gam_drift / gam_drift) );
    double gmaxi   = Kokkos::sqrt(1.0 + up_maxi * up_maxi);

    // Distribution width
    double dist_width = theta * Kokkos::sqrt( ( gmaxi * ( theta + gmaxi * gam_drift ) ) /
                        ( gmaxi * ( theta + 2.0 * u_drift * up_maxi * gam_drift * gam_drift) - 
                        gam_drift * ( u_drift * u_drift + (1.0 + 2.0 * u_drift * u_drift) * up_maxi * up_maxi )));
    
    // set boundaries for udist_parallel
    double up_min = up_maxi - 10.0 * dist_width;
    double up_max = up_maxi + 10.0 * dist_width;

    // Generate udist_parallel
    zeltron_for("generate_uparallel", 0, Ndist + 1, KOKKOS_LAMBDA(int i) {
        udist_parallel(i) = up_min + i * (up_max - up_min) / Ndist;
    });

    // Compute the parallel distribution function
    zeltron_for("compute_drifting_uparallel", 0, Ndist + 1, KOKKOS_LAMBDA(int i) {
        
        double up = udist_parallel(i);
        double gamp = Kokkos::sqrt( 1.0 + up * up );

        // Drifting parallel distribution
        momentum_distribution_parallel(i) = ( 1.0 + gam_drift * gamp / theta ) * 
                                            std::exp( - (up - u_drift) * (up - u_drift) / 
                                            (theta * (gam_drift * gamp + up * u_drift + 1.0)) );
        
    });

    // Compute the cumulative parallel distribution
    this->compute_cumulative(udist_parallel, momentum_distribution_parallel, cumulative_distribution_parallel);

    //--------------------------------------------------------------------------------//
    // Then compute the cumulative distribution of the auxiliary momentum udist_s
    //--------------------------------------------------------------------------------//

    // Define bounds for udist_s
    double us_min = 0.0;
    double us_max = up_max;

    // Generate udist_s
    zeltron_for("generate_us", 0, Ndist + 1, KOKKOS_LAMBDA(int i) {
        udist_s(i) = us_min + i * (us_max - us_min) / Ndist;
    });

    // Compute the auxiliary cumulative distribution function
    zeltron_for("compute_drifting_us", 0, Ndist + 1, KOKKOS_LAMBDA(int i) { // Loop over udist_parallel

        double up   = udist_parallel(i);
        double gamp = Kokkos::sqrt( 1.0 + up * up );

        for (int j = 0; j < Ndist + 1; ++j) { // Loop over udist_s

            double us    = udist_s(j);
            double gam_s = Kokkos::sqrt( 1.0 + us * us );

            // Drifting auxiliary distribution
            momentum_distribution_s(i, j) = us * std::exp( - ( (up - u_drift) * (up - u_drift) + gamp * gamp * gam_drift * gam_drift * us * us ) / 
                                                             (theta * (gam_drift * gamp * gam_s + up * u_drift + 1.0)) );

        }

        // Compute the norm first
        double norm = 0.0;
        
        for (int j = 0; j < Ndist; ++j) { // Loop over udist_s
            // Integration using the trapezoidal rule
            double hu   = udist_s(j+1) - udist_s(j);
            norm += hu * (momentum_distribution_s(i, j+1) + momentum_distribution_s(i, j)) / 2.0;
        }

        // Initialize cumulative distributions
        double cumulative_temp = 0.0;
        cumulative_distribution_s(i, 0) = 0.0;

        // Now compute the cumulative distribution function
        for (int k = 1; k <= Ndist + 1; ++k) {
            double hu = udist_s(k) - udist_s(k-1);
            cumulative_temp += hu * (momentum_distribution_s(i, k) + momentum_distribution_s(i, k-1)) / 2.0 / norm;
            cumulative_distribution_s(i, k) = cumulative_temp;
        }

    });

}

//************************************************************************************//
// Computes the CUMULATIVE distribution function
//************************************************************************************//
void Distributions::compute_cumulative(const ZeltronArray1D<double> m_udist, const ZeltronArray1D<double> m_distribution, ZeltronArray1D<double> &m_cumulative)
{

    // Initialize cumulative distribution
    Kokkos::deep_copy(m_cumulative, 0.0);

    // Compute the norm first
    double norm = 0.0;
    
    zeltron_reduce("compute_norm", 0, m_udist.extent(0)-1, KOKKOS_LAMBDA(int i, double &local_norm) {
        // Integration using the trapezoidal rule
        double hu   = m_udist(i+1) - m_udist(i);
        local_norm += hu * (m_distribution(i+1) + m_distribution(i)) / 2.0;
    }, Kokkos::Sum<double> (norm));

    // Now compute the cumulative distribution function
    zeltron_for("compute_cumulative_distribution", 0, m_udist.extent(0), KOKKOS_LAMBDA(int i) {
        
        for (int j = 0; j < i + 1; ++j) {
            // Integration using the trapezoidal rule
            double hu = m_udist(j+1) - m_udist(j);
            m_cumulative(i) += hu * (m_distribution(j+1) + m_distribution(j)) / 2.0 / norm;
        }

    });

}
//************************************************************************************//
// The destructor
//************************************************************************************//
Distributions::~Distributions()
{
    
}