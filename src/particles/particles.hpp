//************************************************************************************//
// Zeltron++: A particle-in-cell code to explore relativistic plasma astrophysics
// Copyright (C) 2024 Benoit Cerutti (IPAG/CNRS) and contributors (see AUTHORS file)
// Licensed under CeCILL 2.1 License, see LICENSE for more information
//************************************************************************************//

/**
 * @file particles.hpp
 * @brief Definition of the base Particles class which handles a single particle species.
 * @note Two derived classes are implemented for classical PIC and GRPIC.
 */

#pragma once

#include "zeltron.hpp"
#include "fields/fields.hpp"
#include "fields/damping.hpp"
#include "particles/distributions.hpp"
#include "grid/grid.hpp"
#include "setups/boundary_conditions.hpp"

// Forward declaration
class Mpi;
class Setup;

class Particles
{

    public:

    // Constructor
    Particles(const double mass, const double charge, const Fields *myfields, Currents *mycurrents, const Grid *mygrid, Mpi *mpi, int species_index = 0);

    // Update the particle momentum and deposit the currents (in PIC only)
    virtual void push_and_deposit(const int it, Setup *setup);

    // Update the particle momentum and deposit the currents (in GRPIC only)
    virtual void GRpush_and_deposit(const int it, ZeltronArray3D<double> &Dx, ZeltronArray3D<double> &Dy, ZeltronArray3D<double> &Dz,
                                                  ZeltronArray3D<double> &Bx, ZeltronArray3D<double> &By, ZeltronArray3D<double> &Bz, Setup *setup);
    
    // Particle sorting
    void sort();

    // Add new injected particles to the particle array
    void add_injected_particles(const ZeltronParticleArray<double> &injected_particles, const int NP_injected);

    // Compute the total number of particles for a given species (all MPI processes)
    uint64_t total_number_particles() const;

    /**
     * @brief Apply the most common boundary conditions to a single particle
     * @param particle Array containing the particle position and momentum
     * @param xmin, xmax, ymin, ymax, zmin, zmax Local grid boundaries
     * @param dt time step
     * @param damping_strength damping strength for absorbing layers
     * @param dim simulation dimension
     * @param bc boundary conditions for the particles and absorbing layer parameters
     */
    KOKKOS_INLINE_FUNCTION
    static void boundary_conditions(double *particle, 
                                    const double xmin, const double xmax,
                                    const double ymin, const double ymax,
                                    const double zmin, const double zmax,
                                    const double dt, const double damping_strength,
                                    const int dim, const BoundaryConditions &bc)
    {

        // Extract the particle position and momentum
        [[maybe_unused]] double &xpart = particle[0];
        [[maybe_unused]] double &ypart = particle[1];
        [[maybe_unused]] double &zpart = particle[2];
        [[maybe_unused]] double &ux    = particle[3];
        [[maybe_unused]] double &uy    = particle[4];
        [[maybe_unused]] double &uz    = particle[5];
        [[maybe_unused]] double &wght  = particle[6];

        // Check if the particle is leaving the global domain
        [[maybe_unused]] bool is_xmin =              (xpart < xmin);
        [[maybe_unused]] bool is_xmax =              (xpart > xmax);
        [[maybe_unused]] bool is_ymin = (dim > 1) ?  (ypart < ymin) : false;
        [[maybe_unused]] bool is_ymax = (dim > 1) ?  (ypart > ymax) : false;
        [[maybe_unused]] bool is_zmin = (dim > 2) ?  (zpart < zmin) : false;
        [[maybe_unused]] bool is_zmax = (dim > 2) ?  (zpart > zmax) : false;

        //--------------------------------------------------------------------------------//
        // 1. Periodic boundary conditions (by default with MPI)
        //--------------------------------------------------------------------------------//
        
        #ifndef WITH_MPI

            // X-boudary
            if (bc.particles_xmin == 1) {
            xpart += is_xmin * (xmax - xmin);
            }

            if (bc.particles_xmax == 1) {
            xpart -= is_xmax * (xmax - xmin);
            }

            // Y-boundary
            if (bc.particles_ymin == 1) {
            ypart += is_ymin * (ymax - ymin);
            }

            if (bc.particles_ymax == 1) {
            ypart -= is_ymax * (ymax - ymin);
            }

            // Z-boundary
            if (bc.particles_zmin == 1) {
            zpart += is_zmin * (zmax - zmin);
            }

            if (bc.particles_zmax == 1) {
            zpart -= is_zmax * (zmax - zmin);
            }

        #endif

        //--------------------------------------------------------------------------------//
        // 2. Reflective boundary conditions
        //--------------------------------------------------------------------------------//
        
        // X-boundary
        if (bc.particles_xmin == 2) {
        xpart = is_xmin*(2.*xmin - xpart) + !is_xmin*xpart;
        ux    = is_xmin*(-ux) + !is_xmin*ux;
        }

        if (bc.particles_xmax == 2) {
        xpart = is_xmax*(2.*xmax - xpart) + !is_xmax*xpart;
        ux    = is_xmax*(-ux) + !is_xmax*ux;
        }

        // Y-boundary
        if (bc.particles_ymin == 2) {
        ypart = is_ymin*(2.*ymin - ypart) + !is_ymin*ypart;
        uy    = is_ymin*(-uy) + !is_ymin*uy;
        }

        if (bc.particles_ymax == 2) {
        ypart = is_ymax*(2.*ymax - ypart) + !is_ymax*ypart;
        uy    = is_ymax*(-uy) + !is_ymax*uy;
        }

        // Z-boundary
        if (bc.particles_zmin == 2) {
        zpart = is_zmin*(2.*zmin - zpart) + !is_zmin*zpart;
        uz    = is_zmin*(-uz) + !is_zmin*uz;
        }

        if (bc.particles_zmax == 2) {
        zpart = is_zmax*(2.*zmax - zpart) + !is_zmax*zpart;
        uz    = is_zmax*(-uz) + !is_zmax*uz;
        }

        //--------------------------------------------------------------------------------//
        // 3. Absorbing boundary conditions
        //--------------------------------------------------------------------------------//

        // X-boundary
        if (bc.particles_xmin == 3) {
        wght = is_xmin * 0.0 + !is_xmin * wght;
        }

        if (bc.particles_xmax == 3) {
        wght = is_xmax * 0.0 + !is_xmax * wght;
        }

        // Y-boundary
        if (bc.particles_ymin == 3) {
        wght = is_ymin * 0.0 + !is_ymin * wght;
        }

        if (bc.particles_ymax == 3) {
        wght = is_ymax * 0.0 + !is_ymax * wght;
        }

        // Z-boundary
        if (bc.particles_zmin == 3) {
        wght = is_zmin * 0.0 + !is_zmin * wght;
        }

        if (bc.particles_zmax == 3) {
        wght = is_zmax * 0.0 + !is_zmax * wght;
        }

        //--------------------------------------------------------------------------------//
        // 4. Damping boundary conditions
        //--------------------------------------------------------------------------------//
        // If the particle is in an absorbing layer, we apply a gradual damping to its weight
        // following the method of Lehe et al., Phys. Rev. E 106, 045306 (2022).
        if ( (bc.particles_xmin == 4) || (bc.particles_xmax == 4) || 
             (bc.particles_ymin == 4) || (bc.particles_ymax == 4) || 
             (bc.particles_zmin == 4) || (bc.particles_zmax == 4) ) {

                // Compute particle gamma^n+1/2
                double gamma = Kokkos::sqrt(1. + ux*ux + uy*uy + uz*uz);
                
                // Compute particle 3-velocity v^n+1/2
                double vx    = ux / gamma * constants::c;
                double vy    = uy / gamma * constants::c;
                double vz    = uz / gamma * constants::c;
                
                // Position at x^n+1/2
                double xhalf = xpart - 0.5 * vx * dt;
                double yhalf = ypart - 0.5 * vy * dt;
                double zhalf = zpart - 0.5 * vz * dt;
                
                // Position at x^n
                double xold  = xpart - 1.0 * vx * dt;
                double yold  = ypart - 1.0 * vy * dt;
                double zold  = zpart - 1.0 * vz * dt;

                // Initialize
                bool in_layer = false; // Check if the particle is in the absorbing layer
                bool crossed  = false; // Check if the particle has crossed the absorbing layer boundary during the time step
                double norm   = 0.0;   // 1 if fully inside, 0 if fully outside, [0,1] if crossing the boundary during the time step

                // xmin-boundary
                if (bc.particles_xmin == 4) {
                    in_layer = (xhalf < bc.x_abs_min);
                    crossed  = (xold  > bc.x_abs_min);
                    norm = in_layer * (!crossed + crossed * (xpart - bc.x_abs_min) / (vx * dt));
                    wght *= !is_xmin * Damping::factor(damping_strength * norm, xhalf, yhalf, zhalf, bc);
                }

                // xmax-boundary
                if (bc.particles_xmax == 4) {
                    in_layer = (xhalf > bc.x_abs_max);
                    crossed  = (xold  < bc.x_abs_max);
                    norm = in_layer * (!crossed + crossed * (xpart - bc.x_abs_max) / (vx * dt));
                    wght *= !is_xmax * Damping::factor(damping_strength * norm, xhalf, yhalf, zhalf, bc);
                }

                // ymin boundary
                if (bc.particles_ymin == 4) {
                    in_layer = (yhalf < bc.y_abs_min);
                    crossed  = (yold  > bc.y_abs_min);
                    norm = in_layer * (!crossed + crossed * (ypart - bc.y_abs_min) / (vy * dt));
                    wght *= !is_ymin * Damping::factor(damping_strength * norm, xhalf, yhalf, zhalf, bc);
                }

                // ymax boundary
                if (bc.particles_ymax == 4) {
                    in_layer = (yhalf > bc.y_abs_max);
                    crossed  = (yold  < bc.y_abs_max);
                    norm = in_layer * (!crossed + crossed * (ypart - bc.y_abs_max) / (vy * dt));
                    wght *= !is_ymax * Damping::factor(damping_strength * norm, xhalf, yhalf, zhalf, bc);
                }

                // zmin boundary
                if (bc.particles_zmin == 4) {
                    in_layer = (zhalf < bc.z_abs_min);
                    crossed  = (zold  > bc.z_abs_min);
                    norm = in_layer * (!crossed + crossed * (zpart - bc.z_abs_min) / (vz * dt));
                    wght *= !is_zmin * Damping::factor(damping_strength * norm, xhalf, yhalf, zhalf, bc);
                }

                // zmax boundary
                if (bc.particles_zmax == 4) {
                    in_layer = (zhalf > bc.z_abs_max);
                    crossed  = (zold  < bc.z_abs_max);
                    norm = in_layer * (!crossed + crossed * (zpart - bc.z_abs_max) / (vz * dt));
                    wght *= !is_zmax * Damping::factor(damping_strength * norm, xhalf, yhalf, zhalf, bc);
                }

        }

    }
    
    // Destructor
    virtual ~Particles();

    // Total number of particles per species per MPI process
    int m_NP;

    // Total number of particles per species per MPI process with an extra safety factor
    int m_NP_safe;

    // particle charge
    double m_charge;

    // particle mass
    double m_mass;

    // Particle species index
    int m_species_index;

    // Total particle array defined on the device per MPI process
    ZeltronParticleArray<double> m_particles;

    // Particle array buffer defined on the device
    ZeltronParticleArray<double> m_particles_buffer;

    #ifdef WITH_MPI
    // Particle counter leaving the domain towards each MPI neighbor
    ZeltronArray1D<int> Nparticle_out;
    #endif
    
    // List of tags to track
    ZeltronArray1D<uint64_t> tracked_tags;

    // List of the LOCAL tracked particle data: [N_tracked, N_properties]
    ZeltronArray2D<double> tracked_data;

    // List of the GLOBAL tracked particle data: [N_tracked, N_properties, N_timesteps]
    ZeltronArray3D<double> tracked_data_time;

    // Number of properties to track
    int Ntracked_data;

    // Distributions object for particle initialization and momentum distribution
    Distributions *m_distributions;

    protected:

    // Fields
    const Fields *m_fields;

    // Currents
    Currents *m_currents;

    // Grid
    const Grid *m_grid;

    // MPI
    Mpi *m_mpi;

    // time interval
    double m_dt;

    // Particle counter per cell
    ZeltronArray3D<int> m_particles_counter;

    // Particle prefix sum for particle sorting
    ZeltronArray3D<int> m_particles_prefix_sum;

    // Counts the number of particles active particles (i.e., with non-zero weights)
    ZeltronArray1D<int> count_active_particles;

};
