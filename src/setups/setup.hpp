//************************************************************************************//
// Zeltron++: A particle-in-cell code to explore relativistic plasma astrophysics
// Copyright (C) 2024 Benoit Cerutti (IPAG/CNRS) and contributors (see AUTHORS file)
// Licensed under CeCILL 2.1 License, see LICENSE for more information
//************************************************************************************//

/**
 * @file setup.hpp
 * @brief Base class to define the simulation setup. Sets the initial and default boundary conditions for the fields and the particles.
 * @note Select your setup in the input_parameters.ini file and edit the corresponding derived class if needed.
 */

#pragma once

#include "zeltron.hpp"
#include "mpi/mpi.hpp"
#include "grid/grid.hpp"
#include "fields/fields.hpp"
#include "outputs/analysis.hpp"
#include "particles/particles.hpp"
#include "setups/boundary_conditions.hpp"
#include "setups/species_config.hpp"
#include <vector>
#include <string>
#include <map>

class Setup
{

    public:

    // Constructor
    Setup(const Grid *mygrid, Mpi *mpi, Fields *myfields, Analysis *analyze);

    // Declare the particle species for this setup (mass, charge, name)
    virtual std::vector<SpeciesConfig> define_species() = 0;

    // Initialize the boundary conditions from input parameters
    void initialize_boundaries();

    // Initialize the fields
    virtual void set_fields() = 0;

    // Initialize the particles
    virtual void set_particles(const std::map<std::string, Particles*> &species) = 0;

    // Inject particles
    virtual void inject_particles(const double it, const std::map<std::string, Particles*> &species);

    // Customized boundary conditions for the EM fields
    virtual void custom_boundariesE(const double it);
    virtual void custom_boundariesB(const double it);

    // Destructor
    virtual ~Setup();

    // Boundary conditions parameters
    BoundaryConditions bc;

    // Fiducial magnetic field
    double B0;

    // Fiducial plasma number density
    double n0;

    // Fiducial Goldreich-Julian density (for rotating flows)
    double nGJ;
    
    // Dimensionless temperature
    double theta;

    protected:

    // Grid
    const Grid *m_grid;

    // MPI
    Mpi *m_mpi;
    
    // Fields
    Fields *m_fields;

    // Analysis
    Analysis *m_analysis;

    // Set the particle diagnostic tools (if needed in your setup)
    ParticleDiagnostics diagnostics;

};
