##############################
Quickstart
##############################

This page is meant to guide you through the installation and the first execution of Zeltron++ on a single CPU core.
Before you proceed, please make sure that you have installed the required dependencies, as described in the `index <index.html>`_ page.

==================
Installation
==================

First, move to the directory where you want to install Zeltron++ and then clone the repository by typing the following commands in your terminal:

.. code-block:: bash

    git clone --recurse-submodules https://github.com/bcerutti/zeltron_pp.git

This operation will create a new directory called ``zeltron_pp`` in your current working directory and download the Zeltron++ source code into it,
along with the Kokkos library that is defined as a submodule in the code repository.

==========================
Compilation and execution
==========================

Move into the ``zeltron_pp/run`` directory by typing:

.. code-block:: bash

    cd zeltron_pp/run

Then, execute the ``script_run`` script as follows:

.. code-block:: bash

    ./script_run

It will build, compile, and run Zeltron++ on a single CPU core.

.. tip::
    If it does not work, you may need to give the script execution permissions by typing ``chmod +x script_run`` first.

At the end of the compilation step, you should see in your terminal the code logo followed by the list of input parameters,
and then the code printing time step indices as it progresses through the simulation. The output should look like this:

.. code-block:: text

    ====================================================
    |           +                     *                |
    |    *______    _ _   *                           +|
    |    |___  /   | | |         +         _  *  _     |
    |       / / ___| | |_ _ __ ___  _ __ _| |_ _| |_   |
    |  *   / / / _ \ | __| '__/ _ \| '_ \_   _|_   _|  |
    |     / /_|  __/ | |_| | | (_) | | | ||_|   |_|    |
    |*   /_____\___|_|\__|_|  \___/|_| |_|           * |
    |       *           +                      *       |
    ====================================================
    Zeltron++ - A relativistic electromagnetic PIC code 
    Copyright (C) 2024 Benoit Cerutti (IPAG/CNRS)       
    This software is governed by the CeCILL license     
    under French law and abiding by the rules of        
    distribution of free software. See the LICENSE file.
    ====================================================
    Git version: 596a124
    ====================================================
                Input parameters                     
    ====================================================
    Numerical parameters:                               
    ----------------------------------------------------
    Simulation:                              PIC
    Coordinate system:                       cartesian
    Cells along X:                           128
    Cells along Y:                           128
    Cells along Z:                           1
    Particles per cell per species:          5
    ----------------------------------------------------
    Physical parameters:                                
    ----------------------------------------------------
    Physical setup:                          custom
    Xmin:                                    0
    Xmax:                                    128
    Ymin:                                    0
    Ymax:                                    128
    Zmin:                                    0
    Zmax:                                    1
    Fiducial electron skin depth:            10
    Fiducial magnetization:                  1
    Fiducial plasma beta:                    1
    Fiducial bulk flow 4-velocity:           0.5
    Light-cylinder radius (rotating flows):  512
    Magnetic obliquity angle (radians):      0
    Ions-to-electrons mass ratio:            1
    Radiation-reaction Lorentz factor:       0
    ----------------------------------------------------
    Time step:                                          
    ----------------------------------------------------
    Courant-Friedrich-Lewy number:           0.9
    Number of timesteps:                     10001
    Data dump frequency:                     100
    ====================================================
    Initialization in progress...
    Initialization completed! 
    Initialization time: 0.193472 seconds 
    ----------------------------------------------------
    Analysing and dumping data to disk ... 
    Dumping completed! 
    Dumping time: 0.032925 seconds 
    ----------------------------------------------------
    Time step: 10 / 10001
    Computing time per dt: 0.127572 seconds 
    Time step: 20 / 10001
    Computing time per dt: 0.125504 seconds 


If you have been through these steps successfully, congratulations, you have installed and run your first simulation with Zeltron++! 
You are now ready to explore the `user guide <users.html>`_ in the next pages to understand how to configure and run your own simulations.