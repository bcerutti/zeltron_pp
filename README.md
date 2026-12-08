# Zeltron++

Zeltron++ is a (general) relativistic particle-in-cell (PIC) code designed to simulate plasma dynamics from first principles.
It is a complete rewrite of [Zeltron](https://github.com/bcerutti/Zeltron-code) in modern C++.

Thanks to [Kokkos](https://github.com/kokkos/kokkos) and [MPI](https://computing.llnl.gov/tutorials/mpi/), Zeltron++ runs on a wide range of architectures, from laptops to large GPU-accelerated supercomputers.

The code is particularly suited to the study of particle acceleration in relativistic astrophysical plasmas, such as environments around neutron stars and black holes.

## Features

- Explicit multi-dimensional electromagnetic PIC code (1D, 2D, 3D)
- Special- and general-relativistic implementations
- Finite-difference time-domain (FDTD) Maxwell solver
- Boris particle pusher and self-consistent Landau-Lifshitz radiation-reaction force
- Charge-conserving current deposition
- Kokkos-based parallelization for CPU and GPU architectures
- Domain decomposition in all dimensions with MPI parallelization
- Built-in analysis tools and parallel I/O for dumps and checkpoints
- Multiple grid geometries/metrics: Cartesian, cylindrical, spherical, spherical Kerr-Schild, user-defined
- Multiple grid spacing options: uniform, logarithmic, user-defined
- Multiple boundary conditions: periodic, reflective, open, injection, zero-gradient, user-defined
- Ready-to-use setups: Harris sheet, Weibel, relativistic shock, pulsar and black-hole magnetospheres
- Arbitrary number of particle species
- Particle sorting for improved cache efficiency

## Requirements

- C++20 compiler (GCC, Clang, Intel)
- CMake
- Kokkos library (included as a submodule)
- MPI library (OpenMPI or MPICH, optional for serial runs)
- Python 3 (analysis and visualization)

## Quickstart

Clone the repository with submodules:

```bash
git clone --recurse-submodules https://github.com/bcerutti/zeltron_pp.git
```

Move to the run directory:

```bash
cd zeltron_pp/run
```

Run the default script:

```bash
./script_run
```

This script configures, builds, and executes Zeltron++ on a single CPU core.

If needed, make it executable first:

```bash
chmod +x script_run
```

## Documentation

The [full documentation](https://bcerutti.github.io/zeltron_pp/) is available online. Its source is in the `doc/` directory.

Main sections include:

- Methods
- Quickstart
- User guide
- Developer guide
- Performance
- Gallery

## Main Developer

- Benoit Cerutti (CNRS & Univ. Grenoble Alpes, France)

## Terms of Use

Zeltron++ is distributed under the [CeCILL](https://en.wikipedia.org/wiki/CeCILL) license under French law and the rules of distribution of free software.

Published articles using Zeltron++ should acknowledge and cite the code.

## Acknowledgements

Development of Zeltron++ has been supported by the European Research Council (ERC) under the European Union Horizon 2020 research and innovation program (SPAWN, Grant Agreement No. 863412).
