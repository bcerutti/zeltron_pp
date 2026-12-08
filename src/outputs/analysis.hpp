//************************************************************************************//
// Zeltron++: A particle-in-cell code to explore relativistic plasma astrophysics
// Copyright (C) 2024 Benoit Cerutti (IPAG/CNRS) and contributors (see AUTHORS file)
// Licensed under CeCILL 2.1 License, see LICENSE for more information
//************************************************************************************//

/**
 * @file analysis.hpp
 * @brief Analysis class for reconstructing various physical quantities on the fly such as:
 * - timeseries of the total EM and kinetic energy
 * - the particle spectrum
 * - the particle number density
 * - the particle fluxes and energy density
 * - the pressure tensor
 * - and more... add your favourite analysis here!
 */

#pragma once

#include "zeltron.hpp"
#include "grid/grid.hpp"
#include "mpi/mpi.hpp"
#include "outputs/dump.hpp"
#include "fields/fields.hpp"

// Forward declaration of the class Particles
class Particles;

// Structure that contains the particle diagnostics options
struct ParticleDiagnostics {
    bool spectrum = false;
    bool density  = false;
    bool flux     = false;
    bool pressure = false;
};

class Analysis
{

    public:

    // Constructor
    Analysis(const Grid *mygrid, Mpi *mpi, Dump *dump, const Fields *myfields);

    // Check array allocation 
    void check_allocation(const ParticleDiagnostics &diagnostics);

    // Generate the normalized 4-velocity array (log-spaced)
    void generate_ugrid();

    // Computes and dump the total EM energy
    void EM_energy(const int &itime);

    // Computes and dump the total particle kinetic energy
    void kinetic_energy(const Particles *my_particles, const std::string &species, const int &itime);

    // Analyse the particle distribution function:
    // - Compute the particle spectrum
    // - Compute the particle number density
    // - Compute the particle fluxes and energy density
    // - Compute the pressure tensor
    void particles(const Particles *my_particles, const ParticleDiagnostics &diagnostics, const std::string &species = "electrons", const int &itime = 0, const bool dump = 0);
    
    // Analyse the particle distribution function measured by FIDO in GRPIC:
    // - Compute the particle spectrum
    // - Compute the particle number density
    void particles_GR(const Particles *my_particles, const ParticleDiagnostics &diagnostics, const std::string &species = "electrons", const int &itime = 0, const bool dump = 0);

    // Destructor
    ~Analysis(); 

    // Normalized 4-velocity array u=gamma*v/c
    ZeltronArray1D<double> m_ugrid;

    // Particle spectrum defined on the device
    ZeltronArray1D<double> m_spectrum;

    // Particle number density defined on the device
    ZeltronArray3D<double> m_density;

    // Particle fluxes: density * 3-velocity
    // Energy density: density * gamma * mass * c^2
    ZeltronArray3D<double> energy_density;
    ZeltronArray3D<double> Part_Flux_X;
    ZeltronArray3D<double> Part_Flux_Y;
    ZeltronArray3D<double> Part_Flux_Z;

    // Pressure tensor
    ZeltronArray3D<double> Pressure_xx;
    ZeltronArray3D<double> Pressure_xy;
    ZeltronArray3D<double> Pressure_xz;
    ZeltronArray3D<double> Pressure_yy;
    ZeltronArray3D<double> Pressure_yz;
    ZeltronArray3D<double> Pressure_zz;

    private:

    // Fields
    const Fields *m_fields;

    // Grid
    const Grid *m_grid;

    // MPI
    Mpi *m_mpi;

    // Dump
    Dump *m_dump;

};