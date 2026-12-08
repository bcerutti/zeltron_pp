##############################
Input file
##############################

If the predefined setups are sufficient for your needs (see the `next page <users/setups.html>`_), you can configure Zeltron++ solely by editing the input file ``input_parameters.ini``.
The input file is a text file that contains all the parameters needed to run Zeltron++.
It is read by the code at runtime, and the parameters are used to configure the simulation.
Therefore, if you change any parameter in the input file, you do not need to recompile the code before running a new simulation.
Parameters are organized in logical groups that are described in the following. 
Each parameter is defined by a name and a value, separated by an equal sign: ``parameter_name = parameter_value``.
Only the value can be changed by the user. The value can be a double, an integer, or a string. 
Comments are present above each parameter definition and are preceded by a hash sign ``#``.
They are here to explain to you the meaning of the parameter and the possible values it can take.

=========================================
Numerical parameters
=========================================

* ``simulation_type``: admitted values are ``pic`` and ``grpic``. 

    The first one enables the standard special-relativistic PIC scheme, while the second one enables the general-relativistic PIC scheme.

* ``coordinates``: 

    * In PIC admitted values are:

        * ``cartesian``: standard Cartesian coordinate system (x, y, z).
        * ``polar`` and ``cylindrical``: cylindrical coordinate system. ``polar`` is best suited for 2D simulations in the (R, :math:`\phi`) plane, while ``cylindrical`` is best suited for 2D axisymmetric simulations in the (Z, R) plane. 3D simulations in cylindrical coordinates are possible with both.
        * ``spherical``: standard spherical coordinate system (r, :math:`\theta`, :math:`\phi`).

    * In GRPIC admitted values are:

        * ``spherical_KS``: Kerr-Schild metric in spherical coordinates (r, :math:`\theta`, :math:`\phi`).

* ``grid_x``, ``grid_y``, ``grid_z``: admitted values are ``uniform`` and ``logarithmic``.

    They define the grid spacing in the x, y, and z directions, respectively. 

* ``NPX``, ``NPY``, ``NPZ``: positive integers that set in how many MPI processes the domain is decomposed in the x, y, and z directions, respectively.
    
    The total number of MPI processes is given by the product of these three numbers and should correspond to the number of MPI processes you are using to run Zeltron++.
    If MPI is disabled, these parameters are ignored. If a direction is not used in your decomposition (e.g., in 2D simulations), the corresponding parameter should be set to 1.

.. tip::
    If you decompose fewer directions than the simulation dimension, leave undecomposed directions as z first, then y (adapt your setup accordingly if needed). 
    This enables pure 2D/1D MPI decomposition with fewer neighboring processes, else it will keep all directions decomposed with more MPI communication overhead.
    For instance, if you run a 3D simulation and decompose your domain in 2 directions, it is best to set ``NPZ = 1`` rather than ``NPY = 1`` or ``NPX = 1``.

* ``NCX``, ``NCY``, ``NCZ``: positive integers that set the total (full domain) number of cells in the x, y, and z directions, respectively.

    If a direction is not used in your simulation, the corresponding parameter should be set to 1. For instance, in a 2D simulation in the (x, y) plane, you should set ``NCZ = 1``.
    
.. warning::
    If MPI is enabled, the total number of cells in each direction should be divisible by the number of MPI processes in that direction.

.. tip::
    Similarly to the MPI decomposition, if you use fewer directions than the simulation dimension, leave undecomposed directions as z first, then y (adapt your setup accordingly if needed).
    By doing so, the code will automatically switch to a pure 2D/1D simulation, which will save memory and computational time.

* ``PPC``: positive integer that sets the number of particles per cell per species.

    The total number of particles in the simulation is given by the product of this number, the total number of cells in the domain, and the number of species (defined in each setup).

* ``seed``: admitted values are ``0`` or ``1``.

    It sets the random number generator seed. If set to ``1``, the seed is generated randomly at each run using the clock time of the system,
    while if set to ``0``, the seed is fixed and the same for all runs.
    
.. tip::
    The fixed seed option is useful for debugging purposes, as it allows you to reproduce the same simulation multiple times.

* ``filter_passes``: positive integer that sets the number of passes of the spatial digital filter applied to the current density.

    The filter is applied at each time step. It is often used to reduce numerical noise in low particle-per-cell simulations, and to reduce numerical Cherenkov radiation
    appearing for relativistic cold particle beams. If set to ``0``, no filtering is applied.

* ``damping_strength``, ``damping_thickness``: doubles that set the strength and thickness of the damping applied to the fields and the particles at the edges of the simulation domain for absorbing boundary conditions. 

    The thickness is expressed as a fraction of the total domain size along the direction where the absorbing boundary condition is applied.
    
=========================================
Physical parameters
=========================================

* ``setup``: string that sets the physical setup of the simulation.

    * In PIC admitted values are:

        * ``custom``: simplified setup which can be used for testing purposes (x, y, z).
        * ``harris``: classical relativistic Harris current sheet (x,y,z).
        * ``jet``: relativistic cylindrical jet (Z, R, :math:`\phi`).
        * ``michel``: relativistic magnetic monopole (r, :math:`\theta`, :math:`\phi`).
        * ``pulsar``: pulsar magnetosphere (r, :math:`\theta`, :math:`\phi`).
        * ``shear``: relativistic shear flow (x, y, z).
        * ``shock``: relativistic shock (x, y, z).
        * ``weibel``: relativistic two streams (x, y, z).

    * In GRPIC admitted values are:

        * ``bondi``: Spherical magnetized accretion onto a black hole (Kerr-Schild: r, :math:`\theta`, :math:`\phi`).
        * ``wald``: Kerr black hole immersed in a uniform magnetic field aligned with the spin axis (Kerr-Schild: r, :math:`\theta`, :math:`\phi`).
    
* ``xmin``, ``xmax``, ``ymin``, ``ymax``, ``zmin``, ``zmax``: doubles that set the minimum and maximum physical values of the full simulation domain in the x, y, and z directions, respectively.

.. note::
    If a direction is not used in your simulation, the corresponding parameters will be ignored.

* ``de``: double that sets the fiducial electron skin depth of the simulation.

    It is defined as

    .. math::
       d_e = \frac{c}{\omega_{pe}} = \sqrt{\frac{m_e c^2}{4 \pi n_0 e^2}},

    where :math:`\omega_{pe}` is the electron plasma frequency, :math:`n_0` is the fiducial electron number density,
    :math:`e` is the elementary charge, :math:`m_e` is the electron mass, and :math:`c` is the speed of light.
    This parameter is used to set the initial plasma density in the simulation.

* ``sigma0``: double that sets the fiducial plasma (electronic) magnetization of the simulation.

    It is defined as the ratio of the magnetic energy density to the electron rest-mass energy density,

    .. math::
       \sigma_0 = \frac{B_0^2}{4 \pi n_0 m_e c^2},

    where :math:`B_0` is the fiducial magnetic field strength. This parameter is used to set :math:`B_0` in the simulation.
    
.. note::
    In the literature, ``sigma0`` is sometimes referred to as the "cold magnetization".

* ``beta0``: double that sets the fiducial plasma (electronic) beta parameter of the simulation.

    It is defined as the ratio of the plasma thermal pressure to the magnetic pressure,

    .. math::
       \beta_0 = \frac{8 \pi n_0 k_B T_0}{B_0^2},

    where :math:`k_B` is the Boltzmann constant, and :math:`T_0` is the fiducial electron temperature
    This parameter is used to set the initial plasma temperature in the simulation.

* ``u0``: double that sets the fiducial plasma bulk flow 4-velocity of the simulation (if applicable in a given setup).

* ``Rlc``: double that sets the light-cylinder radius for rotating flows. It is defined as

    .. math::
       R_{\rm LC} = \frac{c}{\Omega},

    where :math:`\Omega` is the angular velocity of the plasma or the rotating body (e.g., a star, a disk).

* ``spin``: double between 0 and 1 that sets the dimensionless spin parameter of the Kerr black hole (for GRPIC simulations only). It is defined as

    .. math::
       a = \frac{c J}{G M^2},

    where :math:`J` is the angular momentum of the black hole, :math:`M` is its mass, and :math:`G` is the gravitational constant.

* ``obliquity``: double that sets the obliquity angle in radians of the system (if applicable in a given setup). 

    For instance, in the pulsar setup, it is defined as the angle between the rotation axis and the magnetic axis of the system.

* ``mass_ratio``: double that sets the mass ratio between the ions and the electrons in the simulation defined as :math:`m_i/m_e`, where :math:`m_i` is the target ion mass. For a pair plasma, set this parameter to 1.

* ``gamma_rad``: double that sets the electronic radiation-reaction-limited Lorentz factor in the simulation.

    It is defined as

    .. math::
       \gamma_{\rm rad} = \sqrt{\frac{3 e}{2 r_e^2 B_0}},

    where :math:`r_e` is the classical electron radius.
    This parameter is used to set the normalization of the radiation-reaction force in the simulation. If set to 0, radiation reaction is disabled.

=========================================
Boundary conditions
=========================================

* ``bc_fields_xmin``, ``bc_fields_xmax``, ``bc_fields_ymin``, ``bc_fields_ymax``, ``bc_fields_zmin``, ``bc_fields_zmax``: integer to set the type of boundary condition for the electromagnetic fields in each direction. Admitted values are:

    * ``0``: default value set in each setup.
    * ``1``: periodic.
    * ``2``: reflective. The boundary is a perfect conductor.
    * ``3``: zero-gradient. The fields are extrapolated from the last cell in the domain.
    * ``4``: absorbing. The fields are damped within a region defined by ``damping_strength`` and ``damping_thickness``.
    * ``5``: axis. The boundary is the axis of symmetry in cylindrical or spherical coordinates and the axial symmetry is applied to the fields.
    * ``6``: anchored. The fields are absorbed as in ``4`` and fixed to their initial values within the damping region.

.. note::
    If a direction is not used in your simulation, the corresponding parameters will be ignored.

* ``bc_particles_xmin``, ``bc_particles_xmax``, ``bc_particles_ymin``, ``bc_particles_ymax``, ``bc_particles_zmin``, ``bc_particles_zmax``: integer to set the type of boundary condition for the particles in each direction. Admitted values are:

    * ``0``: default value set in each setup.
    * ``1``: periodic.
    * ``2``: reflective. The particles are reflected at the boundary with no loss of energy.
    * ``3``: absorbing. The particles are removed from the simulation when they reach the boundary.
    * ``4``: damping. The particle weight is gradually damped following `Lehe et al. (2022) <https://scixplorer.org/abs/2022PhRvE.106d5306L/abstract>`_.

=========================================
Time step
=========================================

* ``cfl``: sets the simulation time step as a fraction of the Courant-Friedrichs-Lewy (CFL) limit. It should be a double defined between 0 and 1.

* ``NT``: positive integer that sets the total number of time steps of the simulation.

* ``sort_frequency``: positive integer that sets how often particles are sorted during the simulation in terms of time steps. For optimal performance, recommended values are 15 in 1D, 10 in 2D, and 3 in 3D.

=========================================
Data analysis
=========================================

* ``dump_frequency``: positive integer that sets the frequency of data dumping in number of time steps.

* ``SUBX``, ``SUBY``, ``SUBZ``: subsampling factor of the dumped grid quantities along the x, y, and z directions, respectively. 

.. warning::
    Make sure that the subsampling factor is a divisor of the total number of cells (per MPI subdomain, if applicable) in the corresponding direction.

* ``SUB_PARTICLES``: positive integer that sets how should be subsampled the full list of particles when dumped to disk (if enabled).

.. note::
    If it is not a divisor of the total number of particles (per MPI subdomain, if applicable), the code will round it to the lower divisor.

* ``Nparticles_tracked`` and ``time_track``: number of tracked particles per species, and the number of time steps after which particle tracking begins.

* ``NU``: number of bins for the particle 4-velocity to build the particle spectrum. Bins are logarithmically spaced between ``upmin`` and ``upmax``.

=========================================
Dump datasets
=========================================

Admitted values for these parameters are ``0`` (do not dump) or ``1`` (dump).

* ``dump_fields``: dump the electric and magnetic fields (contravariant components in GR).

* ``dump_current``: dump the contravariant components of the current density times the square root of the spatial metric determinant: :math:`\sqrt{h} J^i`.

* ``dump_densities``: dump the particle number densities of each species (FIDO-measured in GR).

* ``dump_spectra``: dump the particle spectra of each species (FIDO-measured in GR).

* ``dump_divergences``: dump :math:`\nabla \cdot \mathbf{E}` (or :math:`\nabla \cdot \mathbf{D}` in GR), :math:`\nabla \cdot \mathbf{B}`, and the charge density :math:`\rho` (FIDO-measured in GR).

* ``track_particles``: dump the list of ``Nparticles_tracked`` tracked particle data.

* ``dump_particles``: dump the list of all particles subsampled by ``SUB_PARTICLES``.

* ``dump_particle_fluxes``: dumps the particle energy density, :math:`e = \gamma n m c^2`, and the particle flux in each direction, :math:`\mathbf{F} = n \mathbf{v}`, for each species.

* ``dump_pressures``: dump the particle pressure tensor for each species, :math:`P_{ij} = n m c^2 u_i u_j / \gamma`.

=========================================
Checkpointing
=========================================

* ``checkpoint_frequency``: sets the frequency of checkpointing in seconds (walltime).
