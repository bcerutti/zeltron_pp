##############################
Predefined setups
##############################

This page describes in more details the predefined setups that can be used in Zeltron++.
These setups represent classical test cases and benchmarks for relativistic plasma simulations.
They are meant to be the starting point for your own simulations, and to help you create your own setups once you are more familiar with the code.
They are also showcases of the capabilities, boundary conditions and physical regimes that Zeltron++ can simulate.
At this stage in the documentation, we will only describe the setups from a physical point of view. 
The structure of the ``setup`` class and its derived classes are described in the `guide for developers <../developers/index.html>`_.

To help you get started, you will find ready-to-use ``input_parameters_{setup_name}.ini`` files for each setup in the ``zeltron_pp/input`` directory.
To use them as is, simply copy the desired input file to the ``zeltron_pp/run`` directory and rename it to ``input_parameters.ini``
before running the code with ``script_run``. More details on how to configure and run the code are described in the `next page <execution.html>`_.

================================
Setups in Cartesian coordinates
================================

``custom``
----------

This setup is a placeholder for user-defined setups. It does not implement any physical setup, but it can be used as a starting point to create your own setups.
By default, the simulation domain is filled with a uniform plasma of electrons and ions, with no initial fields, and with periodic boundary conditions in all directions.
The particles are initialized with an isotropic Maxwell-Jüttner distribution. 

.. tip::
    Although this setup has little physical interest, it is useful for testing the performance of the code
    and for performing scalability tests on supercomputers under ideal conditions (good load balancing at all times).

``harris``
----------

This setup implements the relativistic Harris current sheet, which is widely used to study magnetic reconnection in relativistic plasmas
(see, e.g., `Cerutti et al. 2013 <https://ui.adsabs.harvard.edu/abs/2013ApJ...770..147C/abstract>`_).
The initial configuration is based on the exact kinetic equilibrium derived in the Appendix A of `Kirk & Skjaeraasen (2003) <https://ui.adsabs.harvard.edu/abs/2003ApJ...591..366K/abstract>`_.
Periodic boundary conditions are applied in all directions. This is only possible for a double current sheet configuration.

The initial magnetic field is along the :math:`x` direction. The first current layer midplane is located at :math:`y = y_{14} = y_{min} + L_y/4`,
while the second layer midplane is located at :math:`y = y_{34} = y_{min} + 3L_y/4`, where :math:`L_y = y_{max} - y_{min}`. The initial magnetic field profile is given by

.. math::

    B_x(y) = - B_0 \tanh\left(\frac{y - y_{14}}{\delta}\right) \rm{,~if}~y < L_y /2, \\
    B_x(y) = ~~ B_0 \tanh\left(\frac{y - y_{34}}{\delta}\right) \rm{,~if}~y > L_y /2,

where :math:`B_0` is the magnetic field strength in the upstream region, and :math:`\delta` is the half-thickness of the current sheet.
The initial particles follow two different distributions: a relativistic drifting Maxwell-Jüttner distribution in the current sheet (often coined as the "drifting" particles),
and a stationary isotropic Maxwell-Jüttner distribution everywhere in the box (the "background" particles).
Within the layers, both species drift in opposite directions along the :math:`z` direction, with a drift 3-velocity :math:`\pm v_{d} = \pm \beta_{d} c`,
and a dimensionless temperature in the comoving frame :math:`\Theta^{\prime}_d = k_B T^{\prime}_d / m c^2`.
The drifting particles carry the current and maintain the pressure equilibrium with the magnetic field.

.. note::
    :math:`\Theta^{\prime}_d` and :math:`\beta_d` cannot be set from the ``input_parameters.ini`` file. They are hardcoded in the definition of the setup.
    Similarly, if you want to add a non-zero guide field component (i.e., an out-of-plane magnetic field component along the :math:`z` direction),
    you will need to modify this parameter inside the setup class, and thus recompile the class after each change.

The background population is characterized by a dimensionless temperature, :math:`\Theta = k_B T / m c^2`.
The initial particle density profile is given by

.. math::

    n(y) = n_0 + n_{d0} \cosh^{-2}\left(\frac{y - y_{14}}{\delta}\right) \rm{,~if}~y < L_y /2, \\
    n(y) = n_0 + n_{d0} \cosh^{-2}\left(\frac{y - y_{34}}{\delta}\right) \rm{,~if}~y > L_y /2,

where :math:`n_0` is the uniform density of the background particles, and :math:`n_{d0}` is the peak density of the drifting particles at the center of the current sheet given by

.. math::

    n_{d0} = \frac{k_B T^{\prime}_d}{4 \pi e^2 \beta^2_d \gamma_d \delta^2},

where :math:`\gamma_d = 1 / \sqrt{1 - \beta^2_d}`.
Finally, the initial layer half-thickness, is given by

.. math::

    \delta = \frac{2 k_B T^{\prime}_d}{\beta_d \gamma_d e B_0}.

.. note:: 
    Although this configuration is a kinetic equilibrium, it is unstable to the tearing mode instability
    (see, e.g., `Zelenyi & Krasnoselskikh 1979 <https://ui.adsabs.harvard.edu/abs/1979SvA....23..460Z/abstract>`_) in the reconnection (x, y) plane,
    as well as the drift-kink instability (see, e.g., `Zenitani & Hoshino 2007 <https://ui.adsabs.harvard.edu/abs/2007ApJ...670..702Z/abstract>`_)
    if running in 3D or in the (y, z) plane. See for yourself by running this setup!

``shear``
----------

Shear flows are ubiquitous in astrophysical plasmas (e.g., jets, accretion disks), and they are often associated with the formation of Kelvin-Helmholtz instabilities.
This setup implements a canonical double shear layer configuration in a Cartesian box with periodic boundary conditions in all directions.

Similarly to the ``harris`` setup, the box is divided into two regions of opposite shear flows, 
with a predefined transition layer of thickness :math:`\delta` between the two regions (set in the setup definition).
The shear flows are along the :math:`x` direction with a 4-velocity :math:`u_x = \pm u_0`. The shear layers are located at :math:`y = y_{14} = y_{min} + L_y/4`
and :math:`y = y_{34} = y_{min} + 3L_y/4`, where :math:`L_y = y_{max} - y_{min}`. 
The beams are initialized with a drifting Maxwell-Jüttner distribution, with a dimensionless temperature in the comoving frame :math:`\Theta^{\prime} = k_B T^{\prime} / m c^2`
determined from the plasma-:math:`\beta` set by the user (``beta0`` in the input file).

``shock``
----------

This setup implements the popular plane-parallel relativistic perpendicular shock configuration, which is widely used to study particle acceleration in relativistic magnetized shocks.
This is relevent in the context of, e.g., pulsar wind nebulae, gamma-ray bursts and relativistic jets.
It is inspired from the study described in `Spitkovsky (2008) <https://ui.adsabs.harvard.edu/abs/2008ApJ...682L...5S/abstract>`_ 
and in `Sironi & Spitkovsky (2009) <https://ui.adsabs.harvard.edu/abs/2009ApJ...698..152S/abstract>`_,
where a relativistic beam is injected from the right boundary of the simulation box, and interacts with a reflecting wall at the left boundary to form a shock.
A moving injector is implemented to add fresh plasma in the upstream as the shock propagates through the box to speed up the simulation.

This setup is meant to describe the evolution of a single shock front (i.e., the reverse or the forward shock) in the frame of the contact discontinuity (modeled here by the reflecting wall).
The beam is injected along the :math:`x` direction with a 4-velocity :math:`u_x = -u_0`.
Periodic boundary conditions are applied in the direction transverse to the beam direction (i.e., :math:`y`, and :math:`z` if 3D).
The magnetic field is uniform in the upstream region and is oriented along the :math:`z` direction, perpendicular to the beam direction.
The motion electric field is enforced for consistency with the beam speed as:

.. math::

    E_y = - \frac{v_0 B_z}{c},

where :math:`v_0` is the 3-velocity of the beam. The strength of the upstream magnetic field in the beam comoving frame is controled by ``sigma0``. 
In the laboratory (simulation) frame, the field is boosted by the beam bulk Lorentz factor, :math:`\Gamma_0 = \sqrt{1 + u^2_0}`, such that :math:`B_z = \Gamma_0 B_0`.
Similarly, the plasma density in the laboratory frame is :math:`n_{\rm lab}= \Gamma_0 n_0`.

.. note::
    The temperature of the injected beam in the co-moving frame, ``theta_beam``, as well as the initial position of the injector, ``xinj0``,
    are defined and set in the ``shock`` setup definition. They cannot be set from the ``input_parameters.ini`` file. 
    Changing these parameters requires modifying the setup class, and thus recompiling the class after each change is required.

``weibel``
----------

This is the classical two-stream configuration, where two counter-propagating beams of electrons and ions are initialized in the simulation box.
This setup is widely used to study the Weibel instability,
which is a key mechanism for mediating the formation of weakly magnetized relativistic shocks and particle acceleration as in the ``shock`` setup.

The box is filled with a uniform neutral plasma, with no initial fields, and with periodic boundary conditions in all directions.
The beams are counter-propagating along the :math:`x` direction, with a 4-velocity :math:`u_x = \pm u_0`.
The beams are initially perfectly cold, i.e., with not temperature in the co-moving frame.

==================================
Setups in cylindrical coordinates
==================================

``jet``
--------

This setup generates a relativistic quasi-force-free cylindrical plasma column in ``cylindrical`` coordinates (:math:`Z, R, \phi`).
It can be regarded as a toy model for studying astrophysical relativistic jets.
This setup also has the advantage of having an exact analytical solution, which is useful for benchmarking the code in cylindrical coordinates.
The solution can be derived from the Grad-Shafranov equation.

In this configuration, we assume that the lower boundary (:math:`Z = Z_{\rm min}`) is a perfectly conducting disk rotating at a constant angular velocity :math:`\Omega_0`.
This velocity is set in the ``input_parameters.ini`` file via the value of the light-cylinder radius, ``Rlc``, :math:`R_{\rm LC} = c / \Omega_0`.
The disk is threaded by a uniform vertical magnetic field aligned with the :math:`Z` axis, :math:`B_z = B_0`.
Any particle or electromagnetic wave leaving the domain through the upper boundary (:math:`Z = Z_{\rm max}`) are absorbed, 
while the outer radial boundary is a perfectly conducting wall and axial symmetry is applied at :math:`R = 0`.
The disk rotation is abruptly truncated at a radius set in the ``jet`` setup definition, ``Rdisk``, beyond which the disk is static.

The box is initially set in vacuum (i.e., no particles). The plasma is injected at the rotating disk surface at a fixed rate with a vertical 4-velocity given by ``u0``.
To set the disk into rotation, the electric field at the disk surface is enforced to the corotation value at all times,

.. math::
    &E_R = - B_0 \left(\frac{R}{R_{\rm LC}}\right),\\
    &E_\phi = 0.

.. important::
    It is important to leave the :math:`E_Z` component free to evolve self-consistently because it is not defined on the disk surface due to the staggered Yee mesh.

Within the rotating zone in the jet at all heights and far from the truncation radius, you can check that the simulation reproduces the following exact force-free solution:

.. math::
    &B_Z = B_0, \quad &E_Z = 0,\\
    &B_R = 0, \quad &E_R = - B_0 \left(\frac{R}{R_{\rm LC}}\right),\\
    &B_\phi = - B_0 \left(\frac{R}{R_{\rm LC}}\right), \quad &E_\phi = 0.\\

In addition to the vertical kick speed, ``u0``, particles are injected at the disk surface with the :math:`E \times B` drift velocity that derives from the above solution.

.. important::
    The above solution is only valid in the force-free limit, i.e., when the plasma inertia is negligible (``sigma0`` :math:`\gg 1`).
    In addition, the plasma density must be sufficiently high to screen any parallel electric field, :math:`\mathbf{E} \cdot \mathbf{B} = 0`, and to maintain the force-free condition.
    This is ensured by setting the plasma density at the disk surface to be above the `Goldreich-Julian density <https://ui.adsabs.harvard.edu/abs/1969ApJ...157..869G/abstract>`_,
    :math:`n_{\rm GJ} = \Omega_0 B_0 / 2 \pi e c`.

==================================
Setups in spherical coordinates
==================================

``michel``
-----------

This setup generates a relativistic quasi-force-free plasma configuration in ``spherical`` coordinates (:math:`r, \theta, \phi`).
It is mostly used as a benchmark for the code in spherical coordinates, and it can also be used as a starting point to study pulsar winds
(see, e.g., `Cerutti et al. 2020 <https://ui.adsabs.harvard.edu/abs/2020A%26A...642A.204C/abstract>`_).
This configuration reproduces the exact monopole solution derived by `Michel (1973) <https://ui.adsabs.harvard.edu/abs/1973ApJ...180L.133M/abstract>`_,
that is given by

.. math::
    &B_r = B_0 \left(\frac{r_\star}{r}\right)^2, \quad &E_r = 0,\\
    &B_\theta = 0, \quad &E_\theta = - B_0 \left(\frac{r_\star}{R_{\rm LC}}\right) \left(\frac{r_\star}{r}\right)\sin\theta,\\
    &B_\phi = - B_0 \left(\frac{r_\star}{R_{\rm LC}}\right) \left(\frac{r_\star}{r}\right) \sin\theta, \quad &E_\phi = 0,

where :math:`B_0` is the magnetic field strength at the star surface, :math:`r_\star` is the star radius, and :math:`R_{\rm LC} = c / \Omega_\star` is the light-cylinder radius. 

The simulation box extends from the star radius, :math:`r = r_\star`, to a maximum radius, :math:`r = r_{\rm max}`.
Any particle or electromagnetic wave leaving the domain through the outer radius are absorbed.
The star is a perfectly conducting sphere rotating at a constant angular velocity :math:`\Omega_\star`.
In the :math:`\theta` direction, the box extends from the north pole, :math:`\theta = 0`, to the south pole, :math:`\theta = \pi`, where axial boundary conditions are applied.

The box is initially set in vacuum (i.e., no particles) and threaded by a perfectly radial magnetic field as in Michel's solution.
The plasma is injected at the star surface at a fixed rate with a radial 4-velocity given by ``u0``. 
In addition to this radial kick speed, particles are injected at the star surface with the :math:`E \times B` drift velocity that derives from Michel's solution.
To set the star into rotation, the electric field at the star surface is enforced to the corotation value at all times,

.. math::
    &E_\theta = - B_0 \left(\frac{r_\star}{R_{\rm LC}}\right) \sin\theta,\\
    &E_\phi = 0.

.. important::
    It is important to leave the :math:`E_r` component free to evolve self-consistently because it is not defined on the star surface due to the staggered Yee mesh.

.. important::
    The above solution is only valid in the force-free limit, i.e., when the plasma inertia is negligible (``sigma0`` :math:`\gg 1`).
    In addition, the plasma density must be sufficiently high to screen any parallel electric field, :math:`\mathbf{E} \cdot \mathbf{B} = 0`, and to maintain the force-free condition.
    This is ensured by setting the plasma density at the star surface to be above the `Goldreich-Julian density <https://ui.adsabs.harvard.edu/abs/1969ApJ...157..869G/abstract>`_,
    :math:`n_{\rm GJ} = \Omega_0 B_0 / 2 \pi e c`.

``pulsar``
-----------

This setup generates a canonical pulsar magnetosphere where plasma is supplied from the star surface
as in `Cerutti et al. 2016 <https://ui.adsabs.harvard.edu/abs/2016MNRAS.456.2092C/abstract>`_.
It is one of the simplest ways to obtain a global PIC model of a pulsar magnetosphere. It assumes no pair creation in the magnetosphere,
and considers a pure electron-positron pair plasma. 
It is not meant to provide the most advanced setup, but it is a good starting point to explore the physics of pulsar magnetospheres with Zeltron++.

The setup is built upon the ``michel`` setup described above, but it implements an inclined (aligned is used in 2D) dipolar magnetic field configuration instead of a monopole.
The initial magnetic field is given by

.. math::
    B_{r} &= \frac{2\mu}{r^3}\left[\sin\chi\sin\theta\cos\left(\Omega t-\phi\right)+\cos\chi\cos\theta\right]\\
    B_{\theta} &= \frac{\mu}{r^3}\left[-\sin\chi\cos\theta\cos\left(\Omega t-\phi\right)+\cos\chi\sin\theta\right]\\
    B_{\phi} &= -\frac{\mu}{r^3}\sin\chi\sin\left(\Omega t-\phi\right),

where :math:`\mu = B_0 r_\star^3` is the magnetic dipole moment, and :math:`\chi` is the magnetic obliquity angle 
which can be set in the ``input_parameters.ini`` file under the parameter ``obliquity``.

==================================
Setups in GR
==================================

``wald``
--------

This setup implements the configuration of a Kerr black hole immersed in a plasma and a uniform magnetic field
as presented in `Parfrey et al. (2019) <https://ui.adsabs.harvard.edu/abs/2019PhRvL.122c5101P/abstract>`_.
This is an ideal setup to study black hole magnetospheres and jet launching mechanisms.
This is also a good benchmark for the electromagnetic field solver in curved spacetime, 
which can be compared to the analytical solution derived by `Wald (1974) <https://ui.adsabs.harvard.edu/abs/1974PhRvD..10.1680W/abstract>`_.

The black hole is spinning with a dimensionless spin parameter, ``a`` that can be set in the ``input_parameters.ini`` file.
The simulation uses spherical Kerr-Schild coordinates, ``spherical_KS`` (:math:`r, \theta, \phi`),
which allows to avoid the coordinate singularity at the event horizon and to place the inner boundary of the simulation domain inside the event horizon.
A zero-gradient boundary condition is applied at the inner boundary,
while the fields are set to the initial values at the outer boundary (i.e., "anchored" boundary condition). 
Particles leaving the radial boundaries are removed from the simulation domain. Axial symmetry is applied at the poles, :math:`\theta = 0` and :math:`\theta = \pi`.

The simulation box is initially set in vacuum (i.e., no particles)
and threaded by a uniform magnetic field aligned with the black hole spin axis given by
the Wald solution. It can explicitly be expressed in terms of potential vector components as

.. math::
    A_t &= \frac{B_0}{2} \left(g_{t\phi} + 2 a g_{tt}\right)\\
    A_r &= \frac{B_0}{2} \left(g_{r\phi} + 2 a g_{rt}\right)\\
    A_\theta &= 0\\
    A_\phi &= \frac{B_0}{2} \left(g_{\phi\phi} + 2 a g_{t\phi}\right),

where :math:`B_0` is the magnetic field strength at infinity, and :math:`g_{\mu\nu}` are the Kerr metric components in Kerr-Schild coordinates 
(see the `GRPIC methods section <../methods/grpic.html>`_).
The :math:`\mathbf{E}` and :math:`\mathbf{B}` fields are then derived from the potential vector using the relations

.. math::
    B^i &= \frac{\epsilon^{ijk}}{\sqrt{h}} \partial_j A_k\\
    E_i &= \partial_i A_t,

where :math:`h` is the determinant of the spatial metric, and :math:`\epsilon^{ijk}` is the Levi-Civita symbol.
A constant plasma supply is ensured by a volumetric injection of particles in the simulation domain at a fixed rate ``injection_rate``, 
wherever the normalized parallel electric field, :math:`\mathbf{D} \cdot \mathbf{B} / B^2`, is larger than a certain threshold ``DdotB_inj``, and at finite temperature in the 
FIDO frame. To avoid over-injection, new particles are added only in regions where the plasma magnetization :math:`\sigma` is above 
a certain threshold ``sigma_inj`` defined in the setup.

``bondi``
----------

This setup captures the classical Bondi accretion onto a black hole in the presence of a magnetic field
as presented in `Figueiredo et al. (2026) <https://www.aanda.org/articles/aa/full_html/2026/07/aa59313-26/aa59313-26.html>`_.
It differs from the ``wald`` setup in the way plasma is injected, but also in the parameter regime considered, in particular plasma magnetization.
Plasma is continuously injected in a spherical shell at the outer parts of the physical domain,
just outside the damping layer, ensuring a steady supply of matter for accretion.
This setup is relevant for weakly accreting black holes such as Sgr A*, or putative dormant stellar-mass black holes.