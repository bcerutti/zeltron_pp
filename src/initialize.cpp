//************************************************************************************//
// Zeltron++: A particle-in-cell code to explore relativistic plasma astrophysics
// Copyright (C) 2024 Benoit Cerutti (IPAG/CNRS) and contributors (see AUTHORS file)
// Licensed under CeCILL 2.1 License, see LICENSE for more information
//************************************************************************************//

#include "initialize.hpp"
#include "git_version.hpp"
#include <iostream>
#include <fstream>
#include <sstream>
#include <unordered_map>
#include <filesystem>

//************************************************************************************//
// Reads and loads input parameters from input_parameters.ini into the params structure
//************************************************************************************//
const inputParams params = []() {

    inputParams init_params;

    // Read input parameters from file
    std::ifstream input_file("input_parameters.ini");

    if (input_file) 
    {
        std::string line; // a variable to store the lines read

        while (std::getline(input_file, line)) // Read all lines
        {
            // Ignore empty lines and comments
            if (line.empty() || line[0] == '#') continue;

            // Parse the line to extract key-value pairs
            std::istringstream iss(line);
            std::string key;

            if (std::getline(iss, key, '=')) {

                std::string value_str;

                if (std::getline(iss, value_str)) {
                    std::istringstream vs(value_str);
                    // Assign values based on the parameter name
                    if      (key == "simulation") vs >> init_params.simulation;
                    else if (key == "coordinates") vs >> init_params.coordinates;
                    else if (key == "grid_x") vs >> init_params.grid_x;
                    else if (key == "grid_y") vs >> init_params.grid_y;
                    else if (key == "grid_z") vs >> init_params.grid_z;
                    else if (key == "NPX") vs >> init_params.NPX;
                    else if (key == "NPY") vs >> init_params.NPY;
                    else if (key == "NPZ") vs >> init_params.NPZ;
                    else if (key == "NCX") vs >> init_params.NCX;
                    else if (key == "NCY") vs >> init_params.NCY;
                    else if (key == "NCZ") vs >> init_params.NCZ;
                    else if (key == "PPC") vs >> init_params.PPC;
                    else if (key == "seed") vs >> init_params.seed;
                    else if (key == "filter_passes") vs >> init_params.filter_passes;
                    else if (key == "damping_strength") vs >> init_params.damping_strength;
                    else if (key == "damping_thickness") vs >> init_params.damping_thickness;
                    else if (key == "setup") vs >> init_params.setup;
                    else if (key == "xmin") vs >> init_params.xmin;
                    else if (key == "xmax") vs >> init_params.xmax;
                    else if (key == "ymin") vs >> init_params.ymin;
                    else if (key == "ymax") vs >> init_params.ymax;
                    else if (key == "zmin") vs >> init_params.zmin;
                    else if (key == "zmax") vs >> init_params.zmax;
                    else if (key == "de") vs >> init_params.de;
                    else if (key == "sigma0") vs >> init_params.sigma0;
                    else if (key == "beta0") vs >> init_params.beta0;
                    else if (key == "u0") vs >> init_params.u0;
                    else if (key == "gamma_rad") vs >> init_params.gamma_rad;
                    else if (key == "Rlc") vs >> init_params.Rlc;
                    else if (key == "spin") vs >> init_params.spin;
                    else if (key == "obliquity") vs >> init_params.obliquity;
                    else if (key == "mass_ratio") vs >> init_params.mass_ratio;
                    else if (key == "bc_fields_xmin") vs >> init_params.bc_fields_xmin;
                    else if (key == "bc_fields_xmax") vs >> init_params.bc_fields_xmax;
                    else if (key == "bc_fields_ymin") vs >> init_params.bc_fields_ymin;
                    else if (key == "bc_fields_ymax") vs >> init_params.bc_fields_ymax;
                    else if (key == "bc_fields_zmin") vs >> init_params.bc_fields_zmin;
                    else if (key == "bc_fields_zmax") vs >> init_params.bc_fields_zmax;
                    else if (key == "bc_particles_xmin") vs >> init_params.bc_particles_xmin;
                    else if (key == "bc_particles_xmax") vs >> init_params.bc_particles_xmax;
                    else if (key == "bc_particles_ymin") vs >> init_params.bc_particles_ymin;
                    else if (key == "bc_particles_ymax") vs >> init_params.bc_particles_ymax;
                    else if (key == "bc_particles_zmin") vs >> init_params.bc_particles_zmin;
                    else if (key == "bc_particles_zmax") vs >> init_params.bc_particles_zmax;
                    else if (key == "cfl") vs >> init_params.cfl;
                    else if (key == "NT") vs >> init_params.NT;
                    else if (key == "sort_frequency") vs >> init_params.sort_frequency;
                    else if (key == "dump_frequency") vs >> init_params.dump_frequency;
                    else if (key == "SUBX") vs >> init_params.SUBX;
                    else if (key == "SUBY") vs >> init_params.SUBY;
                    else if (key == "SUBZ") vs >> init_params.SUBZ;
                    else if (key == "SUB_PARTICLES") vs >> init_params.SUB_PARTICLES;
                    else if (key == "Nparticles_tracked") vs >> init_params.Nparticles_tracked;
                    else if (key == "time_track") vs >> init_params.time_track;
                    else if (key == "NU") vs >> init_params.NU;
                    else if (key == "upmax") vs >> init_params.upmax;
                    else if (key == "upmin") vs >> init_params.upmin;
                    else if (key == "dump_fields") vs >> init_params.dump_fields;
                    else if (key == "dump_currents") vs >> init_params.dump_currents;
                    else if (key == "dump_densities") vs >> init_params.dump_densities;
                    else if (key == "dump_spectra") vs >> init_params.dump_spectra;
                    else if (key == "dump_divergences") vs >> init_params.dump_divergences;
                    else if (key == "track_particles") vs >> init_params.track_particles;
                    else if (key == "dump_particles") vs >> init_params.dump_particles;
                    else if (key == "dump_particle_fluxes") vs >> init_params.dump_particle_fluxes;
                    else if (key == "dump_pressures") vs >> init_params.dump_pressures;
                    else if (key == "checkpoint_frequency") vs >> init_params.checkpoint_frequency;
                }
            }
        }
    }
    else
    {
        std::cout << "ERROR: Cannot open the input file." << std::endl;
    }
    
    // Return the initialized parameters
    return init_params;

}();

//************************************************************************************//
// Constructor
//************************************************************************************//
Initialize::Initialize() 
{

}

//************************************************************************************//
// Create directory if it does not exist
//************************************************************************************//
void Initialize::create_directory(const std::string& dir) const
{
    if (!std::filesystem::exists(dir)) {
         std::filesystem::create_directories(dir);
    }
}

//************************************************************************************//
// Create all data directories
//************************************************************************************//
void Initialize::create_data_directories() const
{
    
    // Directories where the simulation data will be stored
    this->create_directory("./data");
    this->create_directory("./data/currents");
    this->create_directory("./data/densities");
    this->create_directory("./data/divergences");
    this->create_directory("./data/fields");
    this->create_directory("./data/fluxes");
    this->create_directory("./data/particles");
    this->create_directory("./data/pressures");
    this->create_directory("./data/spectra");
    this->create_directory("./data/tracker");

    // Directories where the simulation checkpoints will be stored
    this->create_directory("./checkpoints");
    this->create_directory("./checkpoints/fields");
    this->create_directory("./checkpoints/particles");

}

//************************************************************************************//
// Display the Git version to console
//************************************************************************************//
void Initialize::display_GitVersion() const
{
    std::cout << "Git version: " << GIT_VERSION << std::endl;
}

//************************************************************************************//
// Display the code logo to console
//************************************************************************************//
void Initialize::display_Logo() const
{

    std::cout << "====================================================" << std::endl;
    std::cout << "|           +                     *                |" << std::endl;
    std::cout << "|    *______    _ _   *                           +|" << std::endl;
    std::cout << "|    |___  /   | | |         +         _  *  _     |" << std::endl;
    std::cout << "|       / / ___| | |_ _ __ ___  _ __ _| |_ _| |_   |" << std::endl;
    std::cout << "|  *   / / / _ \\ | __| '__/ _ \\| '_ \\_   _|_   _|  |" << std::endl;
    std::cout << "|     / /_|  __/ | |_| | | (_) | | | ||_|   |_|    |" << std::endl;
    std::cout << "|*   /_____\\___|_|\\__|_|  \\___/|_| |_|           * |" << std::endl;
    std::cout << "|       *           +                      *       |" << std::endl;
    std::cout << "====================================================" << std::endl;
    std::cout << "Zeltron++ - A relativistic electromagnetic PIC code " << std::endl;
    std::cout << "Copyright (C) 2024 Benoit Cerutti (IPAG/CNRS)       " << std::endl;
    std::cout << "This software is governed by the CeCILL license     " << std::endl;
    std::cout << "under French law and abiding by the rules of        " << std::endl;
    std::cout << "distribution of free software. See the LICENSE file." << std::endl;
    std::cout << "====================================================" << std::endl;

}

//************************************************************************************//
// Display the input parameters to console
//************************************************************************************//
void Initialize::display_InputParameters() const
{
    
    std::cout << "====================================================" << std::endl;
    std::cout << "               Input parameters                     " << std::endl;
    std::cout << "====================================================" << std::endl;
    std::cout << "Numerical parameters:                               " << std::endl;
    std::cout << "----------------------------------------------------" << std::endl;
    std::cout << "Simulation:                              " << params.simulation << std::endl;
    std::cout << "Coordinate system:                       " << params.coordinates << std::endl;
    #ifdef WITH_MPI
    std::cout << "Number of processes along X:             " << params.NPX << std::endl;
    std::cout << "Number of processes along Y:             " << params.NPY << std::endl;
    std::cout << "Number of processes along Z:             " << params.NPZ << std::endl;
    #endif
    std::cout << "Cells along X:                           " << params.NCX << std::endl;
    std::cout << "Cells along Y:                           " << params.NCY << std::endl;
    std::cout << "Cells along Z:                           " << params.NCZ << std::endl;
    std::cout << "Particles per cell per species:          " << params.PPC << std::endl;
    std::cout << "----------------------------------------------------" << std::endl;
    std::cout << "Physical parameters:                                " << std::endl;
    std::cout << "----------------------------------------------------" << std::endl;
    std::cout << "Physical setup:                          " << params.setup << std::endl;
    std::cout << "Xmin:                                    " << params.xmin << std::endl;
    std::cout << "Xmax:                                    " << params.xmax << std::endl;
    std::cout << "Ymin:                                    " << params.ymin << std::endl;
    std::cout << "Ymax:                                    " << params.ymax << std::endl;
    std::cout << "Zmin:                                    " << params.zmin << std::endl;
    std::cout << "Zmax:                                    " << params.zmax << std::endl;
    std::cout << "Fiducial electron skin depth:            " << params.de << std::endl;
    std::cout << "Fiducial magnetization:                  " << params.sigma0 << std::endl;
    std::cout << "Fiducial plasma beta:                    " << params.beta0 << std::endl;
    std::cout << "Fiducial bulk flow 4-velocity:           " << params.u0 << std::endl;
    if (params.simulation == "GRPIC") {
    std::cout << "Black hole spin parameter:               " << params.spin << std::endl;
    }
    std::cout << "Light-cylinder radius (rotating flows):  " << params.Rlc << std::endl;
    std::cout << "Magnetic obliquity angle (radians):      " << params.obliquity << std::endl;
    std::cout << "Ions-to-electrons mass ratio:            " << params.mass_ratio << std::endl;
    std::cout << "Radiation-reaction Lorentz factor:       " << params.gamma_rad << std::endl;
    std::cout << "----------------------------------------------------" << std::endl;
    std::cout << "Time step:                                          " << std::endl;
    std::cout << "----------------------------------------------------" << std::endl;
    std::cout << "Courant-Friedrich-Lewy number:           " << params.cfl << std::endl;
    std::cout << "Number of timesteps:                     " << params.NT << std::endl;
    std::cout << "Data dump frequency:                     " << params.dump_frequency << std::endl;
    std::cout << "====================================================" << std::endl;

}

//************************************************************************************//
// Destructor
//************************************************************************************//
Initialize::~Initialize() 
{

}
