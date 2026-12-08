//************************************************************************************//
// Zeltron++: A particle-in-cell code to explore relativistic plasma astrophysics
// Copyright (C) 2024 Benoit Cerutti (IPAG/CNRS) and contributors (see AUTHORS file)
// Licensed under CeCILL 2.1 License, see LICENSE for more information
//************************************************************************************//

/**
 * @file wald.hpp
 * @brief This derived class implements a black hole magnetosphere threaded by a uniform magnetic field.
 * @note In vacuum, this setup reproduces the exact solution found by Wald, Phys. Rev. D 10, 1680 (1974).
 * @note In presence of plasma, it reproduces a quasi-force-free magnetosphere as in Parfrey et al., PRL 122, 035101 (2019).
 */

#pragma once

#include "setups/setup.hpp"

class Wald : public Setup
{

    public:

    // Constructor
    Wald(const Grid *mygrid, Mpi *mpi, Fields *myfields, Analysis *myanalysis);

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
    ~Wald();
    
    private:

    //************************************************************************************//
    /**
     * @brief Compute and return the initial potential vector (normalized to B0)
     * @param r, th, ph : Coordinates
     * @param a         : The black hole spin parameter
     * @return A_t, A_r, A_th, A_ph
     */
    //************************************************************************************//

    KOKKOS_INLINE_FUNCTION
    static double get_At(Metric::CoordSystem coordinates, double r, double th, double ph, double a) {
        auto m = Metric::get_metric_elements(coordinates, r, th, ph, a);
        double beta_r = m.beta_x;
        double hrr    = m.hxx;
        double gtt    = - m.alpha * m.alpha + hrr * beta_r * beta_r; // -alpha^2 + beta^2
        double hrph   = m.hxz;
        return 0.5 * (hrph * beta_r + 2.0 * a * gtt);
    }

    KOKKOS_INLINE_FUNCTION
    static double get_Ar(Metric::CoordSystem coordinates, double r, double th, double ph, double a) {
        auto m = Metric::get_metric_elements(coordinates, r, th, ph, a);
        double hrph   = m.hxz;
        double hrr    = m.hxx;
        double beta_r = m.beta_x;
        return 0.5 * (hrph + 2.0 * a * hrr * beta_r);
    }

    KOKKOS_INLINE_FUNCTION
    static double get_Ath(Metric::CoordSystem coordinates, double r, double th, double ph, double a) {
        return 0.0;
    }

    KOKKOS_INLINE_FUNCTION
    static double get_Aph(Metric::CoordSystem coordinates, double r, double th, double ph, double a) {
        auto m = Metric::get_metric_elements(coordinates, r, th, ph, a);
        double hph    = m.hzz;
        double hrph   = m.hxz;
        double beta_r = m.beta_x;
        return 0.5 * (hph + 2.0 * a * hrph * beta_r);
    }

    // Injected particle array
    ZeltronParticleArray<double> m_injected_particles;

    // Total magnetization on the local grid
    ZeltronArray3D<double> m_sigma_total;

    // Number of injected particle per cell
    int PPC_inj;

    // Injection plasma density rate
    double injection_rate;

    // Define minimum plasma magnetization for plasma injection
    double sigma_inj;
    
    // Define minimum D.B product for plasma injection
    double DdotB_inj;

    // Injection layer boundaries
    double rinj_mini;
    double rinj_maxi;
    double thinj_mini;
    double thinj_maxi;
    
};
