##################################
Grid and MPI domain decomposition
##################################

As we have seen in the previous sections, the first layer of parallelism is achieved by distributing the loop across multiple threads within the device.
The second layer of parallelism in Zeltron++ involves the decomposition of the computational domain across multiple MPI processes. 
This standard procedure allows the workload to be distributed over multiple nodes in a cluster, enabling large-scale simulations.
In this framework, the computational domain is divided into subdomains, each of which is assigned to a different MPI process (e.g., a CPU core or a GPU).

==========================
MPI topology
==========================

The distribution of MPI processes across the full computational domain is determined by the number of processes allocated along each axis 
(i.e., ``NPX``, ``NPY``, and ``NPZ`` in the input file). Their ordering in space is set by the MPI topology. This is done in the ``Mpi`` class
which is located in ``src/mpi/mpi.hpp`` and ``src/mpi/mpi.cpp``. In Zeltron++, we use a standard Cartesian MPI topology. 
Each MPI process is assigned a unique global rank called ``prank`` in the code.
Once the topology is established, each MPI process can determine its coordinates stored in ``coords``, as well as identify their
neighboring MPI processes along each axis. The rank of neighbors for each MPI process is stored in ``neighbors``.
If the decomposition is done along one axis, each process has only two neighbors, one on the left and one on the right.
For a two-dimensional decomposition, each process has 8 neighbors (including diagonal neighbors).
For a three-dimensional decomposition, each process has 26 neighbors (including diagonal neighbors).

.. figure:: ../_static/images/fig_mpi.png
   :width: 70%
   :align: center
   :alt: MPI topology

   MPI topology illustration showing the arrangement of processes on a 2D grid in a 1D (left: ``NPX=9``) and 2D (right: ``NPX=3``, ``NPY=3``) decompositions.

==========================
Local grid
==========================

Once the MPI topology is established, we can assign a specific physical subdomain to each MPI process.
In the general three-dimensional case, the computational domain can be divided along the x, y, and z axes.
Each MPI process is responsible for pushing the particles and updating the fields within its assigned subdomain.
We define a local grid, ``xgp``, ``ygp``, and ``zgp``, as 1D arrays of type ``ZeltronArray1D<double>``
whose elements contain the coordinates of the grid points within the subdomain assigned to the MPI process.
We also define and store the local Yee grid coordinates in the ``xyeep``, ``yyeep``, and ``zyeep`` arrays.
The grid is constructed by the ``Grid`` class located in ``src/grid/grid.hpp`` and ``src/grid/grid.cpp``.

==============================
Ghost cells and MPI exchanges
==============================

To facilitate communications between neighboring MPI subdomains, we define a layer of ghost cells around the local grid.
At the moment, this layer is limited to a single cell thickness. This is sufficient for second order finite-difference schemes as used in the Maxwell solver.
As shown in the figure below, these ghost cells perfectly overlap and store copies of the grid points from neighboring subdomains,
allowing each MPI process to access the boundary data of its neighbors without immediate communication.
Once the field update and current deposition are completed, the ghost cells are updated by exchanging data with neighboring MPI processes.

.. figure:: ../_static/images/fig_subdomain.png
   :width: 70%
   :align: center
   :alt: Subdomain and MPI exchanges

   Illustration of a 1D subdomain (prank) and its ghost cells (shaded), showing how MPI exchanges occur between neighboring subdomains (left and right) in the field solver.
   Red arrows indicate the direction of data exchange between the subdomain and its neighbors.

A similar procedure is applied to the particles. Any particle that moves into a ghost cell
is communicated to the corresponding neighboring MPI process.