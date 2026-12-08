.. Zeltron++ documentation master file, created by sphinx-quickstart on Mon Jul 13 13:57:53 2026.

##############################
Zeltron++ code documentation
##############################

==================
About
==================

Zeltron++ is a (general) relativistic particle-in-cell (PIC) code designed to simulate the dynamics of plasmas from first principles.
It is a complete rewrite of the `Zeltron <https://github.com/bcerutti/Zeltron-code>`_ code in modern C++.
Thanks to the use of the `Kokkos <https://github.com/kokkos/kokkos>`_ and the `MPI <https://computing.llnl.gov/tutorials/mpi/>`_ libraries,
Zeltron++ is able to run on a wide range of architectures, from laptops to the most powerful GPU-accelerated supercomputers.
This code is particularly well-suited to the study of particle acceleration processes in relativistic astrophysical plasmas,
such as those found in the vicinity of neutron stars and black holes.

==================
Features
==================

* Explicit, multi-dimensional (1D, 2D, 3D) electromagnetic particle-in-cell code
* Special- and general-relativistic implementations
* Finite-difference time-domain (FDTD) Maxwell solver
* Boris particle pusher and self-consistent Landau-Lifshitz radiation-reaction force
* Charge-conserving current deposition
* Kokkos-based parallelization for CPU and GPU architectures
* Domain decomposition in all dimensions with MPI parallelization to an arbitrary number of processes
* Efficient built-in analysis tools and parallel I/O for data dumping and checkpointing
* Multiple grid geometries and metrics: Cartesian, cylindrical, spherical, spherical Kerr-Schild, user-defined
* Arbitrary grid spacing: uniform, logarithmic, user-defined
* Wide range of boundary conditions: periodic, reflective, open, injection, zero-gradient, user-defined
* Common ready-to-use astrophysical setups: Harris current sheet, Weibel, relativistic shock, pulsar and black hole magnetospheres
* Handles an arbitrary number of particle species
* Particle sorting for improved cache efficiency

==================
Requirements
==================

* C++20 compiler (GCC, Clang, Intel)
* CMake
* Kokkos library. It is defined as a submodule of the Zeltron++ repository so that it is automatically downloaded and built with the code
* MPI library (OpenMPI, MPICH). It is optional if you want to run Zeltron++ in serial mode
* Python 3 for data analysis and visualization

==================
Terms of use
==================

Zeltron++ is governed by the `CeCILL <https://en.wikipedia.org/wiki/CeCILL>`_ license under French law
and abiding by the rules of distribution of free software.
Published articles that made use of Zeltron++ should be acknowledged and referenced by the authors.

==================
Main developers
==================

* Benoît Cerutti (CNRS & Université Grenoble Alpes, France)

========================
About this documentation
========================

This documentation has been generated on |today| from the following commit:

* Branch: |git_branch|
* Commit: |git_commit|

==================
Acknowledgements
==================

The development of Zeltron++ has been supported by the European Research Council (ERC) under the European Union’s Horizon 2020 research
and innovation program (SPAWN, Grant Agreement No. 863412).

==================
Contents
==================

.. toctree::
   :maxdepth: 3

   methods/index
   quickstart
   users/index
   developers/index
   performance
   gallery

==================
Indices and tables
==================

* :ref:`genindex`
* :ref:`modindex`
* :ref:`search`
