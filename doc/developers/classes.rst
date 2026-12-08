##################################
Classes
##################################

This page lists and describes classes defined in Zeltron++. 
It is not meant to be an exhaustive description. The source code is filled with abundant comments
such that it should be sufficiently self-explanatory if you have reached this stage of the documentation.

.. note::
    In Zeltron++, we deliberately limit the use of templates to minimize the need for recompilation. 
    Instead, we rely on **polymorphism** through inheritance and virtual functions, 
    allowing any physical module to be selected at runtime via the input file. 
    This design is notably applied in all predefined setups, which inherit from a common base class, as well as in the GRPIC 
    versus standard PIC implementations as described in this page below.

    Similarly, to avoid recompilation, we do not use preprocessor directives and variables anywhere in the code.
    The only exception is for enabling MPI, where the preprocessor directive is used as follows:

    .. code-block:: cpp

        #ifdef WITH_MPI
    
        // Write MPI-specific code here

        #endif

======================
``Mpi`` class
======================

``Mpi`` is the abstract base class responsible for the domain decomposition and communications between MPI processes.

It stores the MPI rank, the number of processes, the topology dimensions, the local grid boundaries, and the neighboring ranks. 
The communication patterns specific to one-, two-, and three-dimensional decompositions are implemented by the derived classes:

* ``Mpi1D`` for a one-dimensional decomposition;
* ``Mpi2D`` for a two-dimensional decomposition;
* ``Mpi3D`` for a three-dimensional decomposition.

The MPI-specific methods are available only when the code is compiled with the ``WITH_MPI`` option and preprocessor directives mentioned above.

Locations
--------------

**Base** class location: ``/src/mpi/mpi.hpp`` and ``/src/mpi/mpi.cpp``.

**Derived** class locations:

* ``/src/mpi/mpi1d.hpp`` and ``/src/mpi/mpi1d.cpp``
* ``/src/mpi/mpi2d.hpp`` and ``/src/mpi/mpi2d.cpp``
* ``/src/mpi/mpi3d.hpp`` and ``/src/mpi/mpi3d.cpp``

Class hierarchy
---------------

The ``Mpi`` class defines the common interface. The derived classes implement the topology and communication methods for each spatial decomposition.

.. code-block:: text

    Mpi
    +-- Mpi1D
    +-- Mpi2D
    +-- Mpi3D

Public methods
--------------

``topology``
    Initializes the Cartesian MPI topology and identifies the neighboring processes. 
    This is a pure virtual method implemented by ``Mpi1D``, ``Mpi2D``, and ``Mpi3D``.

``fields``
    Exchanges the field values located at the boundaries of neighboring subdomains.

``currents``
    Exchanges the current values located at the boundaries of neighboring subdomains.

``particles``
    Sends/Receives particles that have left/entered the local subdomain to/from the neighboring MPI processes.

``reset_timer``
    Resets the internal timer used for measuring the duration of MPI communications.

``check_resize_buffers``
    Checks whether a particle array or a particle buffer array is large enough and resizes it when necessary.

``compute_Nparticle_out``
    Counts the particles leaving the local subdomain in the direction of each neighboring process.

    The result is stored in an array containing one entry for each possible neighboring direction.
    The method is executed on the device and uses an atomic operation to update the counters.

Public attributes
-----------------

``prank``
    MPI rank of the current process.

``psize``
    Total number of MPI processes.

``MPI_dim``
    Number of dimensions used for the MPI domain decomposition.

``dim``
    Simulation dimensions.

``NCXp``, ``NCYp``, ``NCZp``
    Number of cells in the local subdomain along the x, y, and z directions.

``i_min``, ``i_max``, ``j_min``, ``j_max``, ``k_min``, ``k_max``
    Index boundaries of the local subdomain.

``size_x``, ``size_y``, ``size_z``
    Size of the global grid along the x, y, and z directions.

``safety_factor``
    Safety factor used when allocating particle communication buffers. 
    Its default value is ``0.5`` meaning that the new buffer size is 50% larger than needed.

    .. warning::
        This safety factor is very important because it limits the number of memory reallocation which are particularly costly on GPUs.

``time_fields``, ``time_currents``, ``time_particles``
    MPI communication times for fields, currents, and particles. Time measurements are done with ``Kokkos::Timer``.

MPI-specific attributes
-----------------------

The following attributes are defined only when ``WITH_MPI`` is enabled:

``comm``
    Cartesian MPI communicator.

``coords``
    Coordinates of the current process in the Cartesian topology.

``neighbors``
    MPI ranks of the neighboring processes.

Private attributes
---------------------

All buffer arrays (grid-based and particle quantities) exchanged during MPI communications are declared as privates attributes in the derived classes.

======================
``Grid`` class
======================

This class generates the global and local (MPI subdomain) Yee and nodal meshes.
It also computes the grid spacing in all directions and the simulation time step available through dedicated accessors.

Location
--------------

``/src/grid/grid.hpp`` and ``/src/grid/grid.cpp``.

Dependencies with other classes
--------------------------------

* ``Mpi``
* ``Dump``

Public methods
--------------

``generate``
    Generates the global and local mesh coordinates, computes the spacing in each direction, and evaluates the
    simulation time step. The global grid coordinates and the time step value are dumped to disk in "x.dat", "y.dat", "z.dat", and "dt.dat" respectively.

``get_dt``
    Returns the time step value computed from the CFL condition.

``get_dx``
    Returns the grid spacing along the x direction.

``get_dy``
    Returns the grid spacing along the y direction.

``get_dz``
    Returns the grid spacing along the z direction.

Public attributes
-----------------

``xg, yg, zg``
    Global mesh coordinates defined on the device. These arrays describe the full simulation domain.

``xgp, ygp, zgp``
    Local mesh coordinates on the device restricted to the current MPI subdomain.

``xyeep, yyeep, zyeep``
    Local Yee-mesh coordinates on the device.

``xgp_host, ygp_host, zgp_host``
    Host copies of the local mesh coordinates. These are used for host-side operations such as output or data
    transfer that cannot be performed directly on the device.

Private attributes
------------------

``dt``
    Time step computed from the CFL condition accessible from outside the class via the ``get_dt()`` accessor.

``dx, dy, dz``
    Grid spacing in the x, y, and z directions accessible from outside the class via the ``get_dx()``, ``get_dy()``, and ``get_dz()`` accessors.
    In the general case, they should be understood as a coordinate-based grid spacing rather than a physical spacing.
    For example, in a logarithmically spaced grid along :math:`x`, :math:`dx` represents a constant spacing in :math:`\log x`.

======================
``Currents`` class
======================

This class manages the current and charge density arrays used in the PIC update.
It is responsible for resetting the current arrays, computing half-step currents in GRPIC configurations,
applying boundary conditions, matching MPI neighbor contributions, and optionally filtering the current field.

Location
--------------

``/src/currents/currents.hpp`` and ``/src/currents/currents.cpp``.

Dependencies with other classes
--------------------------------

* ``Mpi``
* ``Grid``
* ``Setup``

Public methods
--------------

``reset``
    Resets the current and charge-density arrays before a new time step or before recomputing the deposition.

``half``
    Computes half-step currents for GRPIC simulations, when the temporal staggering requires storing intermediate values.

``boundary_conditions``
    Applies the appropriate boundary treatment by assembling contributions from neighboring MPI domains and enforcing the local boundary conditions.

``match_boundaries``
    Matches the current values along MPI boundaries to ensure consistency between neighboring subdomains.

``filter_currents``
    Applies the current filtering procedure.

``digital_filter``
    Implements the isotropic digital filter described by Birdsall & Langdon for current smoothing.

Public attributes
-----------------

``m_Jx, m_Jy, m_Jz``
    Current densities defined on the Yee lattice and stored on the device.

``m_Jx0, m_Jy0, m_Jz0``
    Previous time-step current arrays used in GRPIC simulations.

``m_Jx1, m_Jy1, m_Jz1``
    Full time-step current arrays used in GRPIC simulations to store intermediate or history-dependent values.

``m_rho``
    Charge density array stored on the device.

Private attributes
------------------

``filtered_current``
    Temporary array used during the digital filtering step (if applicable).

======================
``Fields`` class
======================

This abstract base class manages the electromagnetic fields, their time evolution, and the boundary conditions used in the PIC update.
It provides the core interface for updating the electric and magnetic fields, with specialized derived implementations for standard PIC and GRPIC.

Location
--------------

**Base** class location: ``/src/fields/fields.hpp`` and ``/src/fields/fields.cpp``.

**Derived** class locations:

* PIC implementation: ``/src/fields/fields_sr.hpp`` and ``/src/fields/fields_sr.cpp``.
* GRPIC implementation: ``/src/fields/fields_gr.hpp`` and ``/src/fields/fields_gr.cpp``.

Dependencies with other classes
--------------------------------

* ``Mpi``
* ``Grid``
* ``Currents``
* ``Setup``

Public methods
--------------

``pushE``
    Advances the electric field using the finite-difference time-domain update in standard PIC.

``pushB``
    Advances the magnetic field using the finite-difference time-domain update in standard PIC.

``GRpushD``
    Updates the GRPIC FIDO electric field components ``D`` using the finite-difference time-domain method.

``GRpushB``
    Updates the GRPIC FIDO magnetic field components ``B`` using the finite-difference time-domain method.

``computeE``
    Reconstructs the auxiliary electric field ``E`` in GRPIC.

``computeH``
    Reconstructs the auxiliary magnetic field ``H`` in GRPIC.

``half``
    Computes intermediate field values at half time steps when the solver requires staggered temporal storage.

``boundariesE``
    Applies the standard boundary conditions to the electric field.

``boundariesB``
    Applies the standard boundary conditions to the magnetic field.

``divergence``
    Computes the divergence of the field.

``magnetic_flux_function``
    Computes the magnetic flux function for two-dimensional simulations.

Public attributes
-----------------

``m_Ex, m_Ey, m_Ez``
    Electric field components on the device. In GRPIC, these are interpreted as the auxiliary electric field components :math:`E_i`.

``m_Bx, m_By, m_Bz``
    Magnetic field components on the device. In GRPIC, these are the magnetic-like field components :math:`B^i`.

``m_Dx, m_Dy, m_Dz``
    FIDO electric field used in GRPIC, :math:`D^i`.

``m_Hx, m_Hy, m_Hz``
    Auxiliary magnetic field used in GRPIC, :math:`H_i`.

``m_Ex0, m_Ey0, m_Ez0, m_Dx0, m_Dy0, m_Dz0, m_Bx0, m_By0, m_Bz0``
    Initial field arrays.

``m_Ex1, m_Ey1, m_Ez1, m_Dx1, m_Dy1, m_Dz1, m_Bx1, m_By1, m_Bz1``
    Buffer field arrays for the field solver.

``divB, divE, divD``
    Divergence arrays for the magnetic and electric fields.

``flux_function``
    Magnetic flux function solely used in 2D configurations.

.. note::
    Field arrays are stored on the device as 3D arrays, i.e. ``ZeltronArray3D<double>``, regardless of the simulation dimensionality. 
    In lower-dimensional runs, the unused dimensions are set to size 1, so the corresponding loops are effectively inactive and the implementation remains uniform.

======================
``Particles`` class
======================

This abstract base class represents a single particle species and manages its evolution, initialization, sorting, deposition, and boundary treatment.

Location
--------------

**Base** class location: ``/src/particles/particles.hpp`` and ``/src/particles/particles.cpp``.

**Derived** class locations:

* PIC implementation: ``/src/particles/particles_sr.hpp`` and ``/src/particles/particles_sr.cpp``.
* GRPIC implementation: ``/src/particles/particles_gr.hpp`` and ``/src/particles/particles_gr.cpp``.

Dependencies with other classes
--------------------------------

* ``Fields``
* ``Currents``
* ``Grid``
* ``Mpi``
* ``Setup``
* ``Distributions``

Public methods
--------------

``push_and_deposit``
    Updates the particle momentum and deposits the current in the standard PIC formulation.

``GRpush_and_deposit``
    Updates the particle momentum and deposits the current in the GRPIC formulation.

``sort``
    Reorders particles by cell so that the field interpolation and deposition steps remain efficient and local in memory.
    Particle sorting is performed thanks to a prefix sum using the ``Kokkos::parallel_scan`` function. It is applied at every time step.

``add_injected_particles``
    Adds externally injected particles to the species array (if applicable).

``total_number_particles``
    Returns the total number of particles for the species over all MPI processes for diagnostic purposes.

``boundary_conditions``
    Utilitary inline Kokkos function which applies user-defined boundary conditions to a particle.

Public attributes
-----------------

``m_NP``
    Total number of **active** particles per species on the local MPI process subdomain.

``m_NP_safe``
    Number of particles with an extra safety margin for buffer allocation during MPI communication. 
    It corresponds to ``m_NP`` augmented by the ``safety_factor`` defined in the ``Mpi`` class.

``m_charge``
    Particle charge for the species.

``m_mass``
    Particle mass for the species.

``m_species_index``
    Index identifying the species in the list of species managed by the simulation.

``m_particles``
    Device array containing the particles of the species.

``m_particles_buffer``
    Temporary device buffer used to store particles during sorting or MPI communication.

.. important::
    Particle data are stored in specific arrays called ``ZeltronParticleArray`` defined in ``src/utils/arrays.hpp``.
    They are 2D arrays where the first dimension corresponds to the particle index and the second dimension corresponds to the particle properties.
    The particle properties are 8 double numbers including: position, momentum, weight, and tag in this precise order.
    They can be accessed using the particle array as described in the code example below:
    
    .. code-block:: cpp

        // Declare a particle array of NP particles on the device
        ZeltronParticleArray<double> my_particles("my_particles", NP, 8);

        // Loop over all particles
        zeltron_for("access_particle_data", 0, m_NP, KOKKOS_LAMBDA(int i) {

            // Access particle properties using my_particles(i, property_index)
            double x      = my_particles(i, 0); // position x
            double y      = my_particles(i, 1); // position y
            double z      = my_particles(i, 2); // position z
            double ux     = my_particles(i, 3); // momentum ux
            double uy     = my_particles(i, 4); // momentum uy
            double uz     = my_particles(i, 5); // momentum uz
            double weight = my_particles(i, 6); // particle weight
            double tag    = my_particles(i, 7); // particle tag

        });

    They differ from the standard ``ZeltronArray2D`` in the way that they are defined with a Fortran column-major style,
    rather than the standard C++ row-major layout, which allows for more efficient access patterns when dealing with particle data.

``Nparticle_out``
    Device array containing the number of particles leaving the local subdomain toward each MPI neighbor.

``tracked_tags``
    Tags associated with tracked particles.

``tracked_data``
    Local tracked-particle data stored on the device.

``tracked_data_time``
    Global tracked-particle data recorded over several time steps.

``Ntracked_data``
    Number of particle properties tracked during the simulation.

``m_distributions``
    Distribution object used to initialize positions and momenta according to the selected physical setup, see the ``Distributions`` class.

Protected attributes
--------------------

``m_particles_counter``
    Number of particles per cell, used for sorting.

``m_particles_prefix_sum``
    Prefix-sum array used during particle sorting.

``count_active_particles``
    Counts the particles that remain active and carry non-zero weight.

========================
``Distributions`` class
========================

This class generates the particle distribution functions in phase space used to initialize a species, i.e., the particle array ``m_particles`` defined in the ``Particles`` class.
The following distributions are currently implemented:
* Uniform spatial distribution
* Cold-beam velocity distribution
* Maxwell-Juttner momentum distribution
* Drifting Maxwell-Juttner momentum distribution

.. tip::
    This is the place to add new distribution functions as needed.

It also provides utility functions for computing and sampling cumulative distributions, which is the strategy chosen in Zeltron++ to initialize particle momentum distributions.

Location
--------------

``/src/particles/distributions.hpp`` and ``/src/particles/distributions.cpp``.

Dependencies with other classes
--------------------------------

* ``Grid``
* ``Mpi``

.. note::
    The ``Distributions`` class is instantiated inside the ``Particles`` class such that each particle species is automatically created with its own distribution functions.

Public methods
--------------

``spatial_uniform``
    Generates a uniform spatial distribution inside a prescribed injection region.

``clean_injection``
    Remove all the particles located within the injection layer.

``cold_beam``
    Generates a cold-beam velocity distribution in any direction with a prescribed drift momentum.

``maxwell_juttner``
    Generates a relativistic isotropic Maxwell-Juttner momentum distribution.

``drifting_maxwell_juttner``
    Generates a relativistic drifting Maxwell-Juttner distribution along a chosen direction.

``initialize_maxwell_juttner``
    Precomputes the cumulative distribution used to sample the Maxwell-Juttner distribution.

``initialize_drifting_maxwellian``
    Precomputes the cumulative distributions used to sample a drifting Maxwell-Juttner distribution following Swisdak, PoP 20, 062110 (2013).

``compute_cumulative``
    Utility function to compute any cumulative distribution from a given distribution function in 1D.

``sample_distribution1D``
    Samples a one-dimensional distribution function using a uniform random number and the cumulative table. This is a Kokkos_inline function.

``sample_distribution2D``
    Samples a two-dimensional distribution function using a pair of cumulative tables and an interpolation step. This is a Kokkos_inline function.

Public attributes
-----------------

``Ndist``
    Number of grid points used to sample the momentum distribution. This value is fixed to 1000 by default.

``udist``
    Dimensionless momentum grid array for the equilibrium distribution.

``cumulative_distribution``
    Cumulative particle momentum distribution function.

``momentum_distribution``
    Momentum distribution function values on the momentum grid.

``udist_parallel``
    Parallel momentum grid for the drifting Maxwell-Juttner distribution.

``udist_s``
    Auxiliary momentum grid used by the drifting Maxwell-Juttner model.

``momentum_distribution_parallel``
    Parallel momentum distribution function used by the drifting Maxwell-Juttner model.

``cumulative_distribution_parallel``
    Cumulative parallel momentum distribution function used by the drifting Maxwell-Juttner model.

``momentum_distribution_s``
    Two-dimensional auxiliary momentum distribution table used by the drifting Maxwell-Juttner model.

``cumulative_distribution_s``
    Two-dimensional cumulative auxiliary distribution table used by the drifting Maxwell-Juttner model.

======================
``Setup`` class
======================

This abstract base class defines a physical simulation setup. 
It provides a common interface and shared functionality for all specific simulation setups described in the `setup guide <../users/setups.html>`_.
The role of this class and their derived implementations is to initialize the particles and the fields to a specific configuration.
Boundary conditions are also managed by this class, providing default settings and allowing for custom modifications through derived classes.

It provides the interface used to declare the particle species,
initialize the boundary conditions, build the initial electromagnetic fields, and inject or create the species populations required by a given problem.
A derived setup class is selected at runtime from the input parameters and implements the physics specific to a particular configuration such as a magnetic reconnection case, a shear flow, or a rotating magnetosphere.

Location
--------------

**Base** class location: ``/src/setups/setup.hpp`` and ``/src/setups/setup.cpp``.

**Derived** class locations:

* ``/src/setups/*.hpp`` and ``/src/setups/*.cpp`` for the predefined setups used in Zeltron++.

Dependencies with other classes
--------------------------------

* ``Grid``
* ``Mpi``
* ``Fields``
* ``Analysis``
* ``Particles``

Public methods
--------------

``Setup``
    In addition to the usual class initialization, the constructor computes fiducial physical parameters from input file quantities,
    such as the fiducial magnetic field ``B0``, the fiducial plasma density ``n0``, the Goldreich-Julian density ``nGJ``, and the dimensionless temperature ``theta``.
    In derived classes, the constructor sets the default boundary conditions and defines additional setup-specific parameters.

``define_species``
    Lists the particle species needed to be generated for a given setup. The information required is the species name, mass, and electric charge in this order.
    Add as many species as needed for the simulation.
    This method is pure virtual and must be implemented by every concrete setup.

``initialize_boundaries``
    Initializes the boundary conditions structure ``bc`` of type ``BoundaryConditions`` defined in ``src/setups/boundary_conditions.hpp``
    with user-defined values entered in the input file, see the `next page <utilities.html>`_ for more details about this structure. 
    This function is called in the constructor of the setup.

``set_fields``
    Sets the initial electromagnetic field configuration for the setup.
    This method is pure virtual and is implemented in each specific setup.

``set_particles``
    Sets the initial distribution functions for each particle species.

``inject_particles``
    Adds more particles during the simulation, if needed.

``custom_boundariesE``
    Applies a user-defined electric field boundary treatment at a given time step, if needed.

``custom_boundariesB``
    Applies a user-defined magnetic field boundary treatment at a given time step, if needed.

Public attributes
-----------------

``bc``
    Boundary condition structure containing the setup-specific boundary conditions in all direction for the fields and particles.

``B0``
    Fiducial magnetic field amplitude used by the setup as a reference value.

``n0``
    Fiducial plasma density used as reference in the setup.

``nGJ``
    Goldreich-Julian density used for rotating-flow setups.

``theta``
    Dimensionless temperature :math:`\theta = k_B T / (m c^2)`.

.. note::
    We have listed here the common methods and attributes of the ``Setup`` class.
    Other setup-specific methods and variables can be defined in the derived classes as needed.

Protected attributes
--------------------

``diagnostics``
    Particle diagnostics structure to control which particle diagnostics are computed, if needed by the ``inject_particles`` method.

======================
``Analysis`` class
======================

This class reconstructs various physical diagnostics on the fly 
and stores the corresponding quantities in arrays that are dumped to disk for post-processing.
It is responsible for computing the following quantities:

 * timeseries of the total electromagnetic and kinetic energy
 * the particle energy spectrum for each species
 * the particle number density for each species
 * the particle fluxes and energy density for each species
 * the kinetic pressure tensor for each species
 * and more... add your favourite analysis here!

Location
--------------

``/src/outputs/analysis.hpp`` and ``/src/outputs/analysis.cpp``.

Dependencies with other classes
--------------------------------

* ``Grid``
* ``Mpi``
* ``Dump``
* ``Fields``
* ``Particles``

Structure
-----------------

``ParticleDiagnostics``
    Structure containing a list of boolean flags to control which particle diagnostics are computed
    (e.g., spectrum, density) by the ``particle`` and the ``particles_GR`` methods, either for dumping to disk, or
    as an on-the-fly diagnostic for the simulation (e.g., for limiting plasma injection, pair production).
    By default, this structure is initialized with false values for all diagnostics.

Public methods
--------------

``generate_ugrid``
    Builds the logarithmically spaced normalized 4-velocity grid :math:`u = \gamma v / c` and stores it in ``m_ugrid``.
    The grid is written to disk through the ``Dump`` object, as an ASCII file ``u.dat``.

``EM_energy``
    Computes the total electric and magnetic energy contained in the simulation domain
    by summing over all cells using a parallel reduction (``zeltron_reduce``, and ``MPI_Reduce`` if MPI is enabled).
    The total electromagnetic energy is appended to the time series output file ``EM_energy.dat``.

``kinetic_energy``
    Computes the total kinetic energy of one particle species, by summing over all the particles contained in the simulation domain
    using a parallel reduction (``zeltron_reduce``, and ``MPI_Reduce`` if MPI is enabled).
    The total kinetic energy is appended to the time series output file ``Ekin_{species-name}.dat``.

``particles``
    Computes the particle distribution diagnostics for a given species on the grid using atomic operations.
    The following grid-based quantities are computed:
    
    * the particle spectrum in the normalized 4-velocity space
    * the particle number density
    * the particle fluxes and energy density
    * the pressure tensor

    If the dumping option is enabled, the above quantities are dumped to disk as ``.dat`` text files for the spectra
    and as binary ``.zpp`` files for the other grid-based quantities (see also the `output guide <../users/output.html>`_).

``particles_GR``
    Same diagnostic workflow as ``particles`` but adapted to GRPIC configurations.

Public attributes
------------------

``m_ugrid``
    Normalized 4-velocity array used to bin particle energies.

``m_spectrum``
    Device array storing the particle spectrum for the current species.

``m_density``
    Particle number density field accumulated on the grid.

``energy_density``
    Energy density associated with the particle distribution.

``Part_Flux_X``, ``Part_Flux_Y``, ``Part_Flux_Z``
    Components of the particle flux vector, defined as density times velocity.

``Pressure_xx``, ``Pressure_xy``, ``Pressure_xz``, ``Pressure_yy``, ``Pressure_yz``, ``Pressure_zz``
    Components of the pressure tensor associated with the species.

.. note::
    All diagnostic arrays are allocated in the constructor depending on the input file parameters (``0`` if false, ``1`` if true) such as
    ``dump_spectra``, ``dump_densities``, ``dump_particle_fluxes``, and ``dump_pressures``.
    This design keeps the memory footprint minimal while allowing a wide variety of reconstruction outputs.

======================
``Tracker`` class
======================

This class records a subset of particle trajectories during the simulation and dumps them to disk for later analysis.
It is in charge of selecting the subset of particles to be tracked and managing their trajectory data throughout the simulation.

.. note::
    The tracking system is designed to store only a selected subset of particles rather than the full particle population.
    This makes it a lightweight but powerful diagnostic to study particle acceleration, injection, and transport
    in specific regions of phase space.

Location
--------------

``/src/outputs/tracker.hpp`` and ``/src/outputs/tracker.cpp``.

Dependencies with other classes
--------------------------------

* ``Mpi``
* ``Particles``

Public methods
--------------

``initialize``
    Generates the list of particle tags to be tracked during the simulation. Only particles with non-zero tags are considered for tracking.
    This operation is done by the master MPI rank (rank 0) which then broadcasts the list of tracked particle tags to all other MPI ranks.
    Particles are picked randomly starting at time step ``time_track`` set by the user in the input file.

``merge_tracked_data``
    Merges the tracked-particle data produced locally on each MPI rank into a globally consistent structure.
    This is required when several processes independently collect trajectories and must combine them into a single
    output dataset for the same simulation snapshot. This task is done by the master MPI rank (rank 0).

``dump``
    Writes the tracked particle data to disk. The data include the particle state (position, momentum, weight, and tag)
    as well as the electric and magnetic fields sampled at the particle location (see also `here <../users/output.html>`_).

``restore``
    Restores the list of tracked particles from a restart file, allowing the simulation to resume tracking the same subset
    of particles after a restart.

``collect_tracked_data``
    Kokkos inline helper that gathers the state of a tracked particle and stores it into the tracking buffer.
    It is called in the particle pusher loop in the ``Particles::push_and_deposit()`` method.

Private attributes
------------------

``tracked_data_host``
    Host-side array storing the reconstructed tracked-particle data.

``tracked_data_buffer``
    Temporary host buffer used during sorting or reshaping of the tracked-particle arrays.

``tracked_tags_host``
    Host array containing the tags of the tracked particles.

``tracked_tags_map``
    Mapping between a tracked particle tag and its host index. This allows the code to match particles consistently
    across MPI communication and output phases.

``int_time_track``
    Integer time index used to synchronize the tracking dump frequency with the output cadence.

======================
``Dump`` class
======================

This class manages the writing and restoration of simulation data.
It handles time series, grid coordinates, particle spectra, grid-based fields,
particle data, and checkpoint files used to restart a simulation.

.. note::
    ``Dump`` provides a common interface for serial and MPI-enabled executions (using ``MPI_IO``).
    In MPI configurations, distributed data can be written and restored collectively,
    while scalar time-series output is handled by the master process.
    
.. important::
    GPUs cannot write data to disk. All output operations must be done by the host.
    This requires performing a copy of the data from the GPU to the host memory using the ``Kokkos::deep_copy`` function
    before any output operation can be performed.

Location
--------------

``/src/outputs/dump.hpp`` and ``/src/outputs/dump.cpp``.

Dependencies with other classes
--------------------------------

* ``Mpi``

Public methods
--------------

``find_restart_time``
    Finds the latest available checkpoint timestamp for automatic restart.

``timeseries``
    Appends scalar diagnostic values, such as energies or timing information, to a time-series text file.

``grid``
    Writes one-dimensional grid coordinates to disk as a text file.
    The grid can be subsampled, and ghost cells can optionally be excluded. Default is full grid (no subsampling) without ghost cells.

``spectrum``
    Writes the particle spectrum to disk as a text file. Can be used to dump any one-dimensional array to disk.

``field``
    Writes a multidimensional grid-based ``ZeltronArray`` (i.e., a field or current components, particle number densities, etc) 
    to disk using efficient parallel dumping with ``MPI_IO``.
    Arrays dumped to disk for data plotting and postprocessing are subsampled at a rate defined by the user in the input file.
    Ghost cells are also removed.
    This function can also be used to dump the raw electric and magnetic field data including the ghost cell values
    for checkpointing the simulation (set optional parameter to ``bool checkpoint = true``).

``restore_field``
    Reads and dispatches the data of a field component array from a checkpoint to all MPI processes using ``MPI_IO``.

``particles``
    Writes ``ZeltronParticleArray`` data to disk.
    It can either write regular subsampled particle data for postprocessing or create a checkpoint file containing
    the full particle data required for a restart (set optional parameter to ``bool checkpoint = true``).

``restore_particles``
    Reads and dispatches the full particle data from a checkpoint to all MPI processes using ``MPI_IO``.

======================
``Initialize`` class
======================

This class's main responsibility is to read and store input parameters from the ``input_parameters.ini`` file.
Its other functions include setting up the output directories and displaying initial information about the simulation.

Location
--------------

``/src/initialize.hpp`` and ``/src/initialize.cpp``.

``inputParams``
    Structure that stores all input parameters read from the ``input_parameters.ini`` file. 
    This structure is accessible throughout the code via the ``zeltron.hpp`` header file that is common to all source files.

.. warning::
    If you add new parameters in the input file, you must also update the ``inputParams`` structure defined in this class
    to make sure there are properly loaded and accessible throughout the code at runtime.
    Please limit the number of input parameters to a strict minimum. 
    A new item can be added if, for instance, it is a useful physical parameter common to all simulation setups,
    or if it is a flag for a new generic feature of the code. If a parameter is too specific, 
    define it in the derived class instead.

Public methods
--------------

``create_directory``
    Creates a directory if it does not already exist.

``create_data_directories``
    Creates the full directory structure used by the code to store fields, currents, densities, spectra, particle dumps,
    fluxes, pressures, tracker outputs, and restart files.

``display_GitVersion``
    Prints the Git revision of the source tree at runtime, allowing the simulation to be traced back to the exact code version used.

``display_Logo``
    Displays the Zeltron++ logo and the software banner in the console at startup.

``display_InputParameters``
    Prints, if not all, the most important input parameters loaded from the configuration file.

======================
``Simulation`` class
======================

This abstract base class orchestrates the full PIC simulation workflow.
It owns the main runtime objects, selects the MPI decomposition, initializes the diagnostics,
and provides the interface for the setup-specific update routines used by the concrete PIC and GRPIC implementations.
It is called from the ``main.cpp`` file which instantiates the appropriate ``Simulation`` derived class, 
``PIC`` or ``GRPIC`` as selected in the input file, and that contains the main loop in time.

Location
--------------

**Base** class location: ``/src/simulation.hpp`` and ``/src/simulation.cpp``.

**Derived** class locations:

* PIC implementation: ``/src/pic.hpp`` and ``/src/pic.cpp``.
* GRPIC implementation: ``/src/grpic.hpp`` and ``/src/grpic.cpp``.

Dependencies with other classes
--------------------------------

* ``Mpi``
* ``Grid``
* ``Fields``
* ``Currents``
* ``Setup``
* ``Particles``
* ``Analysis``
* ``Dump``
* ``Tracker``

Public methods
--------------

``initialize``
    Initializes the MPI decomposition based on the simulation dimensionality and the number of processes requested in the input file.
    It then creates an ``Initialize`` object to read and load input parameters, it builds the output directory tree
    and displays the launch banner and parameter summary.
    The MPI topology is created afterward when MPI support is enabled.

``generate_setup``
    Pure virtual method responsible for creating and initializing all simulation objects and the physical setup used by the simulation.
    This is implemented in the derived PIC or GRPIC classes.

``update_particles``
    Pure virtual method that advances the particle species and performs the particle push and deposition step.

.. note::
    This method is left empty in the ``GRPIC`` implementation because 
    the particle pusher is intertwined with the field solver, so everything is done in the ``update_fields`` method.

``update_fields``
    Pure virtual method that advances the electromagnetic fields in time.

.. note::
    The ``update_particles`` and ``update_fields`` methods are the core routines for advancing the simulation in time.
    They contain all integration steps explicitly as presented in the `methods section <../methods/index.html>`_.

``analyze_and_dump``
    Pure virtual method that triggers the diagnostic routines and writes the selected physical quantities to disk.
    It also displays to console various timing information, including the performance of the code 
    which is measured as the walltime to push a single particle per MPI rank per time step.

``restart``
    Pure virtual method used to resume a simulation from the latest checkpoint.

``checkpoint``
    Pure virtual method used to write the simulation state to disk at regular walltime intervals.

``finalize``
    Stops the Kokkos timing and prints the total wall-clock time needed by the simulation.
    This is the final step before exiting the run.

Protected attributes
--------------------

``species``
    Vector of particle species managed by the simulation. 
    The code can handle an arbitrary number of species specified in each setup.

``species_names``
    Names associated with each particle species as specified in each setup.

``species_map``
    Mapping between species names and their corresponding particle objects.

``trackers``
    Vector of tracking objects used to record selected particle trajectories during the run.

``timer``
    Kokkos timer used to measure the timing of the main computational phases.

``time_init, tpush, tfields, tdump, tmpi, tcheck, trestart, time_sim, tstep``
    Timing counters for initialization, particle pushing, field updates, diagnostics, MPI operations, checkpoints,
    restart, total simulation time, and the current time step.

``time_restart``
    Restart time step value used to resume a simulation from a checkpoint.
