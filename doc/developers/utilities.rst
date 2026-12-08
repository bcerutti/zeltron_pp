##################################
Utilitary functions
##################################

To avoid code duplication and to improve readability, utilitary functions are grouped into separate header files
and dedicated namespaces so that they can be reused throughout the code.

===============================
``zeltron.hpp``
===============================

This is the main header file of the Zeltron++ code, which includes all other necessary headers and sets up the core functionalities.
It loads the core Kokkos environment through the header file ``Kokkos_Core.hpp``, 
as well as the MPI environment through the header file ``mpi.h``. Other useful utilitary headers throughout the code are also included here.
For convenience, we also define two aliases:

* ``Device`` which is an alias for ``Kokkos::DefaultExecutionSpace``, meaning the default execution space for Kokkos kernels (CPU or GPU depending on the configuration used).

* ``Layout`` which is an alias for ``Kokkos::LayoutRight``, meaning the default memory layout for multi-dimensional Kokkos views (with the exception of particle arrays).

===============================
``constants.hpp``
===============================

List of fundamental physical and mathematical constants grouped in the ``constants`` namespace. Add more as needed.
By default, we adopt the convention of setting all physical constants to 1.

===============================
``arrays.hpp``
===============================

Defines the Zeltron arrays as described in `this page <arrays.html>`_.

===============================
``loop.hpp``
===============================

Defines parallel loops as described in `the kernels page <kernels.html>`_.

===============================
``reduce.hpp``
===============================

Defines parallel reduction as described in `the kernels page <kernels.html>`_.

===============================
``random.hpp``
===============================

Contains a function to generate a Kokkos random pool (``Kokkos::Random_XorShift64_Pool``).
It can be seeded using a fixed seed for reproducibility or the system clock time for non-deterministic behavior.
This option can be set from the input file.

===============================
``all_setups.hpp``
===============================

Includes the list of all setup headers for the Zeltron++ code.

===============================
``boundary_conditions.hpp``
===============================

Defines the structure ``BoundaryConditions`` which contains all the information about the boundary conditions used in the simulation.
Parameters are loaded from the user-defined input file, or set to default values in the setup classes.

===============================
``species_config.hpp``
===============================

Defines the structure ``SpeciesConfig`` which contains basic information about a particle species, 
including its name (``std::string name``), its mass (``double mass``), and its electric charge (``double charge``).

===============================
``spacing.hpp``
===============================

This header defines the utilities used to compute the mesh spacing and the mapping between physical positions and discrete indices.
The functions are grouped in the ``Spacing`` namespace and support multiple grid types through the ``GridType`` enum.
At the moment, the code implements:

* ``Uniform``
* ``Logarithmic``

This makes it possible to build either a regular Cartesian grid or a logarithmically stretched mesh while keeping identical interfaces for the rest of the code.

.. tip::
    You can add your favorite grid types in this header file.

``enum class GridType { Uniform, Logarithmic };``
    Enumerates the supported grid families.

``get_grid_type``
    Converts a string such as ``"uniform"`` or ``"logarithmic"`` into the corresponding ``GridType`` value.

.. note::
    This conversion is needed here because the string type is not supported in Kokkos kernels.

``length``
    Computes a characteristic mesh length between two coordinates for a given grid family.
    For a uniform grid, it evaluates the linear spacing divided by ``norm``.
    For a logarithmic grid, it computes the logarithmic spacing using ``log(xmax) - log(xmin)``.

``position``
    Returns the coordinate of a grid point from its offset index.
    For a uniform mesh, this is simply ``xmin + offset * dx``.
    For a logarithmic mesh, it evaluates the coordinate using an exponential mapping.

``get_cell_index``
    Maps a particle position to the index of the corresponding cell.
    This is the function used when a particle is located in the mesh and must be assigned to the right cell
    for interpolation or deposition routines.

.. note::
    All functions are declared as ``KOKKOS_INLINE_FUNCTION`` because they are intended to be used primarily within Kokkos device kernels.

==============================
``metric.hpp``
==============================

This header defines the geometry and coordinate-system utilities required for curvilinear coordinates
and relativistic spacetime metric evaluations. The functions are grouped in the ``Metric`` namespace.

The code supports several coordinate systems:

* ``Cartesian``: regular Cartesian coordinates :math:`x, y, z`
* ``Polar``: polar coordinates :math:`R, \phi, Z`
* ``Cylindrical``: cylindrical coordinates :math:`Z, R, \phi`
* ``Spherical``: spherical coordinates :math:`r, \theta, \phi`
* ``Spherical_KS``: spherical Kerr-Schild coordinates (GR) :math:`r, \theta, \phi`

.. tip::
    You can add your favorite coordinate system and space-time metric by extending the ``CoordSystem`` enum
    and implementing the corresponding functions described below.

``small_offset``
    Defines a small numerical offset used to avoid division by zero on the axis in cylindrical and spherical coordinates.
    By default it is fixed to :math:`10^{-10}`.

``enum class CoordSystem { Cartesian, Polar, Cylindrical, Spherical, Spherical_KS };``
    Enumerates the coordinate systems supported by the metric utilities.

``get_coordinates``
    Converts a string describing the coordinate system into the corresponding ``CoordSystem`` enum value.

``struct Metric_elements``
    Defines the metric elements structure. This structure stores the local metric quantities at a given position, including the lapse ``alpha``, shift components ``beta_x``, ``beta_y``, ``beta_z``,
    the spatial metric components ``hxx``, ``hyy``, ``hzz``, ``hxy``, ``hxz``, ``hyz``, their inverse counterparts,
    and the determinant-related quantities ``sqrt_h`` and ``sqrt_htilde``.

``get_metric_elements``
    Computes and fills and returns the metric elements structure described above (``Metric_elements``)
    at a given position in the selected coordinate system.

``struct Tetrad_elements``
    Defines the tetrad elements structure (useful in GR only). 
    This structure stores the spatial tetrad and inverse tetrad matrices used to convert between coordinate-based and physical vector components.

``get_tetrad_elements``
    Computes and fills and returns the tetrad elements structure described above (``Tetrad_elements``)
    at a given position in the selected coordinate system.

``position_to_cartesian``
    Converts a particle position from curvilinear coordinates into Cartesian coordinates.

``position_to_curvilinear``
    Converts a particle position from Cartesian coordinates into the selected curvilinear system.

``vector_to_cartesian``
    Converts vector components from curvilinear to Cartesian coordinates.

``vector_to_curvilinear``
    Converts vector components from Cartesian to curvilinear coordinates.

``remap_to_cartesian``
    Remaps both the particle position/momentum and the electromagnetic fields from curvilinear to Cartesian coordinates.

``remap_to_curvilinear``
    Remaps particle variables from Cartesian to curvilinear coordinates for local computations in the chosen coordinate system.

``covariant_to_coordinates``
    Converts covariant vector components into coordinate-based components using the local tetrad.

``coordinates_to_covariant``
    Converts coordinate-based components into covariant components.

``contravariant_to_coordinates``
    Converts contravariant components into coordinate-based components.

``cell_volume``
    Computes the local cell volume in the selected geometry, accounting for the determinant of the spatial metric.

.. note::
    As in the ``spacing.hpp`` header file, all functions are defined as ``KOKKOS_INLINE_FUNCTION`` to ensure they can be used inside Kokkos parallel kernels.

======================
``deposition.hpp``
======================

Contains the set of current deposition schemes used in the simulation under the namespace ``Deposition``.
At the moment, the code implements the charge-conserving "zigzag" method by Umeda et al., CPC 156, 73 (2003).
This is the place to add your favorite current deposition scheme if needed.

======================
``damping.hpp``
======================

Under the namespace ``Damping``, this header file contains functions used to damp electromagnetic fields and currents
in the absorbing layers, if applicable. The function ``Damping::factor`` returns the absorbing coefficient at any location in space.
It is based on a gradual exponential damping profile, returning a value between 0 (full damping) and 1 (no damping).
You can adjust the damping profile here according to your simulation needs.

======================
``interpolation.hpp``
======================

Functions for interpolating field values at arbitrary positions within the simulation grid under the namespace ``Interpolation``.
At the moment, the linear interpolation scheme in 1D, 2D and 3D is implemented (``Interpolation::linear``).
This is usually good enough, but it can be extended to higher-order interpolation if needed here.

======================
``pusher.hpp``
======================

This header file contains the particle pusher algorithms under the namespace ``Pusher``.
These functions are responsible for updating the particle positions and momenta according to the chosen integration scheme.
Current supported pushers are:

``Pusher::boris``
    The standard and beloved relativistic Boris pusher (e.g., Birdsall & Langdon 1985) that updates the particle momentum according to the Lorentz force.

``Pusher::radiation_reaction``
    The particle pusher that accounts for the classical Landau-Lifshitz radiation-reaction force
    following Tamburini et al., NJPh 12, 123005 (2010) integration scheme.

``Pusher::position``
    Updates the particle position knowing the new velocity.

``Pusher::coordinate_push``
    Update the particle position and momenta in presence of metric-induced forces for GRPIC applications.