//************************************************************************************//
// Zeltron++: A particle-in-cell code to explore relativistic plasma astrophysics
// Copyright (C) 2024 Benoit Cerutti (IPAG/CNRS) and contributors (see AUTHORS file)
// Licensed under CeCILL 2.1 License, see LICENSE for more information
//************************************************************************************//

#include "simulation.hpp"
#include "mpi/all_mpi.hpp"

using namespace constants;

//************************************************************************************//
// Constructor
//************************************************************************************//
Simulation::Simulation(int argc, char* argv[])
{

    // Initialize all the objects
    mpi               = nullptr;
    dump              = nullptr;
    grid              = nullptr;
    currents          = nullptr;
    fields            = nullptr;
    setup             = nullptr;
    analyze           = nullptr;

    // Initialize the particle diagnostic structure from input parameters
    diagnostics.spectrum = params.dump_spectra;
    diagnostics.density  = params.dump_densities;
    diagnostics.flux     = params.dump_particle_fluxes;
    diagnostics.pressure = params.dump_pressures;

    // Time measuements initialization
    time_init = 0.0;
    time_sim  = 0.0;
    tstep     = 0.0;
    tpush     = 0.0;
    tfields   = 0.0;
    tdump     = 0.0;
    tmpi      = 0.0;
    tcheck    = 0.0;

}

//************************************************************************************//
// Initialize the simulation
//************************************************************************************//
void Simulation::initialize()
{

    // Initialize MPI
    // 3D simulation
    if (params.NCZ > 1) { 
        if (params.NPZ > 1) {
            // 3D decomposition
            mpi = new Mpi3D();
        } else if (params.NPY > 1) {
            // 2D decomposition
            mpi = new Mpi2D();
        } else {
            // 1D decomposition
            mpi = new Mpi1D();
        }
    // 2D simulation
    } else if (params.NCY > 1) { 
        if (params.NPY > 1) {
            // 2D decomposition
            mpi = new Mpi2D();
        } else {
            // 1D decomposition
            mpi = new Mpi1D();
        }
    // 1D simulation
    } else {
        mpi = new Mpi1D();
    }
    
    // Initialization of Zeltron++, load input parameters
    Initialize initZeltron;

    if (mpi->prank == 0)
    {
        initZeltron.create_data_directories();
        initZeltron.display_Logo();
        initZeltron.display_GitVersion();
        initZeltron.display_InputParameters();
    }

    // Initialize MPI topology
    #ifdef WITH_MPI
    mpi->topology();
    #endif 

}

//************************************************************************************//
// Finalize the simulation
//************************************************************************************//
void Simulation::finalize()
{

    // Measure final walltime
    Kokkos::fence();
    time_sim = timer.seconds() - time_init;

    if (mpi->prank == 0)
    {
        std::cout << "----------------------------------------------------" << std::endl;
        std::cout << "Job completed!"<< std::endl;
        std::cout << "Total walltime time: " << time_sim << " seconds" << std::endl;
        std::cout << "----------------------------------------------------" << std::endl;
    }

}

//************************************************************************************//
// Destructor
//************************************************************************************//
Simulation::~Simulation()
{
    // Delete the objects
    delete mpi;
    delete grid;
    delete currents;
    delete fields;
    for (auto *sp : species)  delete sp;
    for (auto *tr : trackers) delete tr;
    delete dump;
    delete analyze;
    delete setup;
}
