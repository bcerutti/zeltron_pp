//************************************************************************************//
// Zeltron++: A particle-in-cell code to explore relativistic plasma astrophysics
// Copyright (C) 2024 Benoit Cerutti (IPAG/CNRS) and contributors (see AUTHORS file)
// Licensed under CeCILL 2.1 License, see LICENSE for more information
//************************************************************************************//

/**
 * @file shock.hpp
 * @brief This derived class implements a classical relativistic plane-parallel shock setup to study shock formation and particle acceleration.
 *        A cold beam is perfectly reflected at the left boundary and interacts with the incoming flow to form a shock. 
 *        A moving injector is implemented to add fresh plasma in the upstream as the shock propagates through the box.
 * @note This setup is inspired by Spitkovsky, ApJ 682, L5 (2008) and Sironi & Spitkovsky, ApJ 698, 1523 (2009).
 */

#pragma once

#include "setups/setup.hpp"

class Shock : public Setup
{

    public:

    // Constructor
    Shock(const Grid *mygrid, Mpi *mpi, Fields *myfields, Analysis *myanalysis);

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
    ~Shock();

    // Initial position of the injector
    double xinj0;
    
    private:

    // Injected particle array
    ZeltronParticleArray<double> m_injected_particles;

    // Number of injected particle per cell
    int PPC_inj;

    // bulk flow 3-velocity normalized to c
    double v0;

    // Lab frame density
    double nlab;

    // Lab frame magnetic field
    double Blab;

    // Dimensionless lab-frame temperature of the beam
    double theta_beam;

};
