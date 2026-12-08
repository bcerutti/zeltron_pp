//************************************************************************************//
// Zeltron++: A particle-in-cell code to explore relativistic plasma astrophysics
// Copyright (C) 2024 Benoit Cerutti (IPAG/CNRS) and contributors (see AUTHORS file)
// Licensed under CeCILL 2.1 License, see LICENSE for more information
//************************************************************************************//

/**
 * @file initialize.hpp
 * @brief Reads and displays input parameters, creates data directories, and displays the code logo and Git version.
 */

#pragma once

#include "zeltron.hpp"

// This structure contains the input parameters for the simulation.
// All initialized to zero by default.
struct inputParams
{
    std::string simulation="PIC";
    std::string coordinates="cartesian";
    std::string grid_x="uniform";
    std::string grid_y="uniform";
    std::string grid_z="uniform";
    int NPX=0;
    int NPY=0;
    int NPZ=0;
    int NCX=0;
    int NCY=0;
    int NCZ=0;
    int PPC=0;
    bool seed=true;
    int filter_passes=0;
    double damping_strength=0.0;
    double damping_thickness=0.0;
    std::string setup="custom";
    double xmin=0.0;
    double xmax=0.0;
    double ymin=0.0;
    double ymax=0.0;
    double zmin=0.0;
    double zmax=0.0;
    double de=0.0;
    double sigma0=0.0;
    double beta0=0.0;
    double u0=0.0;
    double Rlc=0.0;
    double spin=0.0;
    double obliquity=0.0;
    double mass_ratio=0.0;
    double gamma_rad=0.0;
    int bc_fields_xmin=0;
    int bc_fields_xmax=0;
    int bc_fields_ymin=0;
    int bc_fields_ymax=0;
    int bc_fields_zmin=0;
    int bc_fields_zmax=0;
    int bc_particles_xmin=0;
    int bc_particles_xmax=0;
    int bc_particles_ymin=0;
    int bc_particles_ymax=0;
    int bc_particles_zmin=0;
    int bc_particles_zmax=0;
    double cfl=0.0;
    int NT=0;
    int sort_frequency=0;
    int dump_frequency=0;
    int SUBX=0;
    int SUBY=0;
    int SUBZ=0;
    int SUB_PARTICLES=0;
    int Nparticles_tracked=0;
    int time_track=0;
    int NU=0;
    double upmax=0.0;
    double upmin=0.0;
    bool dump_fields=false;
    bool dump_currents=false;
    bool dump_densities=false;
    bool dump_spectra=false;
    bool dump_divergences=false;
    bool track_particles=false;
    bool dump_particles=false;
    bool dump_particle_fluxes=false;
    bool dump_pressures=false;
    double checkpoint_frequency=0.0;
};

// Global declaration of the input parameters
extern const inputParams params;

class Initialize
{

    public:
    
    // Constructor
    Initialize();

    // Create directory if it does not exist
    void create_directory(const std::string& dir) const;

    // Create all data directories
    void create_data_directories() const;
    
    // Display the Git version to console
    void display_GitVersion() const;

    // Print the code logo to console
    void display_Logo() const;

    // Display the input parameters
    void display_InputParameters() const;

    // Destructor
    ~Initialize();

};

