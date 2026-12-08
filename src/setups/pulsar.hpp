//************************************************************************************//
// Zeltron++: A particle-in-cell code to explore relativistic plasma astrophysics
// Copyright (C) 2024 Benoit Cerutti (IPAG/CNRS) and contributors (see AUTHORS file)
// Licensed under CeCILL 2.1 License, see LICENSE for more information
//************************************************************************************//

/**
 * @file pulsar.hpp
 * @brief This derived class implements a (inclined) pulsar magnetosphere in the spirit of Cerutti et al., A&A 695, A93 (2025).
 * @note This setup is not meant to be used as a benchmark, but rather as a research setup to explore the physics of pulsar magnetospheres. It will evolve in future releases.
 */

#pragma once

#include "setups/setup.hpp"

class Pulsar : public Setup
{

    public:

    // Constructor
    Pulsar(const Grid *mygrid, Mpi *mpi, Fields *myfields, Analysis *myanalysis);

    // Declare the particle species
    std::vector<SpeciesConfig> define_species() override;

    // Initialize the fields
    void set_fields() override;

    // Initialize the particles
    void set_particles(const std::map<std::string, Particles*> &species) override;

    // Inject particles
    void inject_particles(const double it, const std::map<std::string, Particles*> &species) override;

    // Customized boundary conditions for the EM fields
    void custom_boundariesE(const double it) override;
    void custom_boundariesB(const double it) override;

    // Destructor
    ~Pulsar();
    
    private:

    //************************************************************************************//
    /**
     * @brief Compute and return the initial magnetic field
     * @param r, th, ph : Coordinates
     * @param mu        : The magnetic moment of the star
     * @param chi       : The obliquity angle of the star
     * @param Omega_t   : Normalizing length
     * @return Br, Bth, Bph
     */
    //************************************************************************************//

    KOKKOS_INLINE_FUNCTION
    static double get_Br(double r, double th, double ph, double mu, double chi, double Omega_t) {
        return 2.0 * mu / (r * r * r) * ( sin(chi) * sin(th) * cos(Omega_t - ph) + cos(chi) * cos(th));
    }

    KOKKOS_INLINE_FUNCTION
    static double get_Bth(double r, double th, double ph, double mu, double chi, double Omega_t) {
        return       mu / (r * r * r) * (-sin(chi) * cos(th) * cos(Omega_t - ph) + cos(chi) * sin(th));
    }

    KOKKOS_INLINE_FUNCTION
    static double get_Bph(double r, double th, double ph, double mu, double chi, double Omega_t) {
        return     - mu / (r * r * r) * ( sin(chi) * sin(Omega_t - ph));
    }

    // Injected particle array
    ZeltronParticleArray<double> m_injected_particles;

    // Number of injected particle per cell
    int PPC_inj;

    // Injected particle density at the surface of the star
    double ninj;
    
};
