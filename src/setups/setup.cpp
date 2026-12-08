//************************************************************************************//
// Zeltron++: A particle-in-cell code to explore relativistic plasma astrophysics
// Copyright (C) 2024 Benoit Cerutti (IPAG/CNRS) and contributors (see AUTHORS file)
// Licensed under CeCILL 2.1 License, see LICENSE for more information
//************************************************************************************//

#include "setups/setup.hpp"

using namespace constants;

//************************************************************************************//
// The constructor
//************************************************************************************//
Setup::Setup(const Grid *mygrid, Mpi *mpi, Fields *myfields, Analysis *myanalysis) : m_grid(mygrid), m_mpi(mpi), m_fields(myfields), m_analysis(myanalysis)
{

    // fiducial magnetic field B0=m*c^2/(e*de)*sqrt(sigma0)
    this->B0 = me * c * c / (e * params.de) * std::sqrt(params.sigma0);

    // Fiducial plasma number density: n0=m*c^2/(4*pi*e^2*de^2)
    this->n0 = me * c * c / (4.0 * pi * e * e * params.de * params.de);

    // Fiducial Goldreich-Julian density: n0 = Omega * B0 / (2 * pi * e * c) = B0 / (2 * pi * e * Rlc)
    this->nGJ = this->B0 / (2.0 * pi * e * params.Rlc);

    // Dimensionless temperature: theta = kT/(mc^2) = sigma0*beta0/2
    this->theta = params.sigma0 * params.beta0 / 2.0;

    // Initialize the boundary conditions
    this->initialize_boundaries();

}

//************************************************************************************//
// Initialize the boundary conditions from input parameters
//************************************************************************************//
void Setup::initialize_boundaries()
{
    
    // Copy input parameters on the device
    auto dparams = params;

    // Fields
    this->bc.fields_xmin = dparams.bc_fields_xmin;
    this->bc.fields_xmax = dparams.bc_fields_xmax;
    this->bc.fields_ymin = dparams.bc_fields_ymin;
    this->bc.fields_ymax = dparams.bc_fields_ymax;
    this->bc.fields_zmin = dparams.bc_fields_zmin;
    this->bc.fields_zmax = dparams.bc_fields_zmax;
    // Particles
    this->bc.particles_xmin = dparams.bc_particles_xmin;
    this->bc.particles_xmax = dparams.bc_particles_xmax;
    this->bc.particles_ymin = dparams.bc_particles_ymin;
    this->bc.particles_ymax = dparams.bc_particles_ymax;
    this->bc.particles_zmin = dparams.bc_particles_zmin;
    this->bc.particles_zmax = dparams.bc_particles_zmax;
    // Absorbing layer parameters (if applicable)
    this->bc.width_x   = dparams.damping_thickness * (dparams.xmax - dparams.xmin);
    this->bc.width_y   = dparams.damping_thickness * (dparams.ymax - dparams.ymin);
    this->bc.width_z   = dparams.damping_thickness * (dparams.zmax - dparams.zmin);
    this->bc.x_abs_min = dparams.xmin + this->bc.width_x;
    this->bc.x_abs_max = dparams.xmax - this->bc.width_x;
    this->bc.y_abs_min = dparams.ymin + this->bc.width_y;
    this->bc.y_abs_max = dparams.ymax - this->bc.width_y;
    this->bc.z_abs_min = dparams.zmin + this->bc.width_z;
    this->bc.z_abs_max = dparams.zmax - this->bc.width_z;

}

//************************************************************************************//
// Inject particles
//************************************************************************************//
void Setup::inject_particles(const double it, const std::map<std::string, Particles*> &species)
{
    // Void by default (no injection)
}

//************************************************************************************//
// Customized boundary conditions for the EM fields
//************************************************************************************//
void Setup::custom_boundariesE(const double it)
{
    // Void by default (no customized boundary conditions)
}

void Setup::custom_boundariesB(const double it)
{
    // Void by default (no customized boundary conditions)
}

//************************************************************************************//
// Destructor
//************************************************************************************//
Setup::~Setup()
{

}