//************************************************************************************//
// Zeltron++: A particle-in-cell code to explore relativistic plasma astrophysics
// Copyright (C) 2024 Benoit Cerutti (IPAG/CNRS) and contributors (see AUTHORS file)
// Licensed under CeCILL 2.1 License, see LICENSE for more information
//************************************************************************************//

/**
 * @file  jet.hpp
 * @brief This derived class implements a relativistic cylindrical (quasi-) force-free jet.
 * @note  This setup reproduces the exact solution of the pulsar equation in cylindrical coordinates.
 */

#pragma once

#include "setups/setup.hpp"

class Jet : public Setup
{

    public:

    // Constructor
    Jet(const Grid *mygrid, Mpi *mpi, Fields *myfields, Analysis *myanalysis);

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
    ~Jet();
    
    private:

    // Injected particle array
    ZeltronParticleArray<double> m_injected_particles;

    // Number of injected particle per cell
    int PPC_inj;

    // Injected particle density at the surface of the star
    double ninj;

    // Disk radius
    double Rdisk;
    
};
