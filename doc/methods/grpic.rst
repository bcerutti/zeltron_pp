##############################
GRPIC
##############################

The general relativistic implementation of Zeltron++ is based on `Parfrey et al. (2019) <https://ui.adsabs.harvard.edu/abs/2019PhRvL.122c5101P/abstract>`_.
This page is meant to provide a brief overview of the modifications that are specific to general relativistic implementations.
The spirit of the PIC approach is unchanged, and the reader is referred to the previous page for a description of the canonical PIC method.
In what follows, we will use the usual convention by setting :math:`G = c = M = 1`, where :math:`M` is the mass of the central black hole.
We will use the :math:`(-,+,+,+)` signature for the metric, and we will use Greek indices to denote spacetime components (:math:`\mu = 0,1,2,3`)
and Latin indices to denote spatial components (:math:`i = 1,2,3`).

========================================
3+1 formalism and metric
========================================

To preserve the maximum of physical intuition, as well as code architecture, 
it is convenient to implement general relativity in the so-called "3+1 formalism" (see e.g. `Gourgoulhon 2007 <https://ui.adsabs.harvard.edu/abs/2007gr.qc.....3035G/abstract>`_).
The spirit of this formalism is to split the four-dimensional spacetime into three-dimensional spatial hypersurfaces (the "absolute space")
and a one-dimensional time direction ("absolute time"). 
This decomposition is numerically convenient because it allows to keep track of a single coordinate time to advance the simulation, :math:`t`,
and a fixed three-dimensional grid of coordinates :math:`x^i`.

In the `ADM form <https://ui.adsabs.harvard.edu/abs/1959PhRv..116.1322A/abstract>`_, the spacetime metric is decomposed as follows:

.. math::
   ds^2 = g_{\mu\nu} dx^\mu dx^\nu = -\alpha^2 dt^2 + h_{ij} (dx^i + \beta^i dt) (dx^j + \beta^j dt),

where :math:`\alpha` is the "lapse" function, :math:`\beta^i` is the "shift vector", and :math:`h_{ij}` is the spatial metric.
In the matrix form, the metric and inverse metric can be written as:

.. math::
   g_{\mu\nu} = \begin{pmatrix}
   \beta^2 - \alpha^2 & \beta_j\\
   \beta_i & h_{ij}
   \end{pmatrix}, \quad
   g^{\mu\nu} = \begin{pmatrix}
   -1/\alpha^2 & \beta^j/\alpha^2\\
   \beta^i/\alpha^2 & h^{ij} - \beta^i\beta^j/\alpha^2
   \end{pmatrix}.

The metric determinant is given by :math:`g = -\alpha^2 h`, where :math:`h` is the determinant of the spatial metric :math:`h_{ij}`.
The lapse function represents the proper time measured by a special observer that can be defined at each point in space,
called the "fiducial observer" (FIDO), who is at rest in the spatial hypersurface. It can also be interpreted as the 
gravitational redshift factor between the FIDO and an observer at infinity.
The shift vector, :math:`\beta^i`, represents the 3-velocity at which the FIDO moves with respect to the coordinate grid.
All physical quantities are measured in the FIDO frame, while we will refer to coordinate-based quantities as those "measured" on the grid.
This is schematically illustrated in the figure below.

.. figure:: ../_static/images/fig_fido.png
   :width: 60%
   :align: center
   :alt: FIDO illustration

   Schematic illustration of the fiducial observer (FIDO) frame.

Zeltron++ accepts any stationary metric in the 3+1 form, i.e., :math:`\partial_t g = 0`.
The most commonly used metric for current GRPIC applications is the Kerr metric, which describes the spacetime around a rotating black hole.
The code uses the spherical Kerr-Schild coordinates (:math:`t, r, \theta, \phi`), which have the advantage to penetrate the event horizon without coordinate singularities.
The spatial metric elements in these coordinates are given by:

.. math::
    h_{ij} = \begin{pmatrix}
    1 + z & 0 & -a\sin^2\theta \left(1 + z\right)\\
    0 & \rho^2 & 0\\
    -a\sin^2\theta \left(1 + z\right) & 0 & \frac{\Sigma^2 \sin^2\theta}{\rho^2}
    \end{pmatrix},
    \quad
    h^{ij} = \begin{pmatrix}
    \frac{\Sigma^2}{\rho^2\left(\rho^2+2r\right)} & 0 & \frac{a}{\rho^2}\\
    0 & \frac{1}{\rho^2} & 0\\
    \frac{a}{\rho^2} & 0 & \frac{1}{\rho^2\sin^2\theta}
    \end{pmatrix},


where :math:`a` is the dimensionless black hole spin parameter, :math:`z = 2r/\rho^2`, and :math:`\rho^2 = r^2 + a^2\cos^2\theta`,
and :math:`\Sigma^2 = (r^2 + a^2)^2 - a^2 \Delta \sin^2\theta` with :math:`\Delta = r^2 - 2r + a^2`.
The lapse function and shift vector are given by:

.. math::
    \alpha = \frac{1}{\sqrt{1+z}}, \quad
    \beta^i = \left(\frac{z}{1+z}, 0, 0\right).

The square root of the spatial metric determinant is given by :math:`\sqrt{h} = \rho^2 \sin\theta / \alpha`.

========================================
Equation of motion and particle pusher
========================================

In curved spacetime, the equation of motion of a charged particle in the 3+1 formalism can be written as follows:

.. math::
    \frac{du_i}{dt} = -\gamma \partial_i \alpha + u_j\partial_i\beta^j-\frac{\alpha}{2\gamma}\partial_i\left(h^{jk}\right)u_j u_k 
    + \alpha\frac{q}{m}\left(D_i+\sqrt{h}\epsilon_{ijk}\frac{h^{jl}u_l}{\gamma}B^k\right),

where :math:`u_i` is the covariant spatial momentum, :math:`\gamma=\sqrt{1 + h^{ij}u_i u_j}` is the FIDO measured particle Lorentz factor,
:math:`q/m` is the charge-to-mass ratio of the particle, :math:`\epsilon_{ijk}` is the Levi-Civita symbol, and
:math:`D_i` and :math:`B^i` are the electric and magnetic fields measured by the FIDO (see next section), respectively.
The first three terms on the right-hand side of the equation represent the gravitational force induced by the spacetime curvature, while the last term represents the Lorentz force.
The coordinate 3-velocity is given by

.. math::
    v^i = \frac{dx^i}{dt} = \alpha\frac{h^{ij}u_j}{\gamma}-\beta^i.

To preserve the attractive properties of the Boris pusher introduced in the flat-spacetime PIC method,
the equation of motion is solved in three steps using a `Strang splitting scheme <https://en.wikipedia.org/wiki/Strang_splitting>`_
which separates the gravitational and electromagnetic forces.
In a first step, the particle momentum is updated by half a time step using the Lorentz force only.
Then, a full time step push is performed using the gravitational force only. 
This step is done using an `implicit midpoint method <https://en.wikipedia.org/wiki/Midpoint_method>`_. Ten iterations are performed to ensure good convergence.
Finally, the particle momentum is updated by another half time step using the Lorentz force only which concludes the full time step particle push.

While the gravitational force is directly solved in the coordinate frame, the integration of the Lorentz force
requires to remap the components of the electromagnetic field and particle momentum in the locally inertial frame, where the Boris pusher (or equivalent) can be applied.
To this end, the code uses a tetrad formalism to define a local orthonormal frame at each point in space.

For the electromagnetic field, the remapping is done as follows:

.. math::
    D_{\hat{i}} = e^{j}_{\hat{i}} D_j,\\
    B^{\hat{i}} = e^{\hat{i}}_j B^j.

where :math:`e^{\hat{i}}_j` and :math:`e^{j}_{\hat{i}}` are the tetrad matrix and its inverse that transform the coordinate basis to the local orthonormal basis.
For the covariant components of the particle momentum, the remapping is done as follows:

.. math::
    u_{\hat{i}} = e^{j}_{\hat{i}} u_j.

At the end of each electromagnetic push, the particle momentum is remapped back to the coordinate frame using the inverse transformation, as

.. math::
    u_i = e^{\hat{j}}_i u_{\hat{j}}.\\

In Kerr-Schild coordinates, the tetrad matrix and its inverse are given by (see `Takahashi 2007, Appendix C <https://ui.adsabs.harvard.edu/abs/2007MNRAS.382..567T/abstract>`_):

.. math::
    e^{\hat{i}}_j = \begin{pmatrix}
    \frac{1}{\sqrt{h^{rr}}} & 0 & \frac{h_{r\phi}}{\sqrt{h_{\phi\phi}}}\\
    0 & \sqrt{h_{\theta\theta}} & 0\\
    0 & 0 & \sqrt{h_{\phi\phi}}
    \end{pmatrix}, \quad
    e^{j}_{\hat{i}} = \begin{pmatrix}
    \sqrt{h^{rr}} & 0 & 0\\
    0 & \frac{1}{\sqrt{h_{\theta\theta}}} & 0\\
    \frac{h^{r\phi}}{\sqrt{h^{rr}}} & 0 & \frac{1}{\sqrt{h_{\phi\phi}}}
    \end{pmatrix}.

=========================================
Maxwell's equations in curved spacetime
=========================================

For the field solver, we follow the 3+1 formalism of Maxwell's equations given by `Komissarov 2004 <https://ui.adsabs.harvard.edu/abs/2004MNRAS.350..427K/abstract>`_.
In this formalism, they take the familiar form of their flat-spacetime counterparts,

.. math::
    \boldsymbol{\nabla}\cdot\mathbf{D} &= 4\pi\rho, \quad
    &\boldsymbol{\nabla}\cdot\mathbf{B} = 0,\\
    \boldsymbol{\nabla}\times\mathbf{E} &= -\frac{\partial\mathbf{B}}{\partial t}, \quad
    &\boldsymbol{\nabla}\times\mathbf{H} = 4\pi\mathbf{J} + \frac{\partial\mathbf{D}}{\partial t}.

where :math:`\mathbf{D}` and :math:`\mathbf{B}` are the electric and magnetic fields measured by the FIDO, respectively, 
:math:`\rho` is the FIDO-measured charge density, and :math:`\mathbf{J}` is the coordinate-based current density.
Two auxiliary fields appear in the equations, :math:`\mathbf{E}` and :math:`\mathbf{H}`, which are related to the FIDO-measured fields by the following constitutive relations:

.. math::
    \mathbf{E} = \alpha\mathbf{D} + \boldsymbol{\beta}\times\mathbf{B}, \\
    \mathbf{H} = \alpha\mathbf{B} - \boldsymbol{\beta}\times\mathbf{D}.

Omitting the divergence equations, the set of equations to solve in the field solver, in component form, are:

.. math::
    \frac{\partial D^i}{\partial t} &= \frac{\epsilon^{ijk}}{\sqrt{h}} \partial_j H_k - 4\pi J^i,\\
    \frac{\partial B^i}{\partial t} &= -\frac{\epsilon^{ijk}}{\sqrt{h}} \partial_j E_k,\\
    E_i &= \alpha D_i + \epsilon_{ijk} \sqrt{h} \beta^j B^k,\\
    H_i &= \alpha B_i - \epsilon_{ijk} \sqrt{h} \beta^j D^k.

Maxwell's equations are solved using the same FDTD scheme as in the flat-spacetime case in curvilinear coordinates (i.e., the Yee scheme).
The auxiliary fields are reconstructed at each time step from the FIDO-measured fields using the constitutive relations above.
As in flat spacetime, the electric fields (i.e., :math:`\mathbf{D}` and :math:`\mathbf{E}`) are defined at the edges of the Yee mesh,
while the magnetic fields (i.e., :math:`\mathbf{B}` and :math:`\mathbf{H}`) are defined at the faces of the Yee mesh.

.. important::
    The apparent similarity of the equations to their flat-spacetime counterparts hides
    many extra difficulties in the numerical implementation, because the auxiliary fields are mixing field components living in different locations on the Yee mesh.
    The covariant to contravariant transformation (and vice versa) poses similar difficulties, and thus it must be done with care.
    To maintain a second-order accuracy of the scheme, the auxiliary fields are reconstructed at the appropriate locations on the Yee mesh.
    This operation is done using a linear interpolation scheme weighted by the spatial metric determinant, :math:`\sqrt{h}`.

In GR, the Courant-Friedrichs-Lewy (CFL) condition is given by

.. math::
    \frac{1}{\Delta t} \geq \alpha\sqrt{\frac{h^{ij}}{\Delta x^i \Delta x^j}} + \frac{\beta^i}{\Delta x^i}.

=========================================
Current deposition in curved spacetime
=========================================

As we have seen in the previous section, we need to deposit the coordinate-based current density, :math:`J^i`, in the field solver.
Particle fluxes are thus computed using the coordinate-based particle velocities, :math:`v^i=dx^i/dt`, and the current deposition is done using
the ZigZag scheme. As in the flat-spacetime curvilinear case, we compute :math:`\sqrt{h} J^i` such that the charge-conservation property is preserved.

================================
Full integration scheme
================================

The full integration scheme of Zeltron++ in curved spacetime is substantially more complex than the flat-spacetime case and can be described as follows:

We start the time step with :math:`\mathbf{x}^{n+1/2}`, :math:`\mathbf{u}^{n}`, :math:`\mathbf{B}^{n-1}`, :math:`\mathbf{D}^{n-1/2}`, :math:`\mathbf{B}^{n}`,
:math:`\mathbf{D}^{n+1/2}`, and :math:`\mathbf{J}^{n}`.

* Compute :math:`\mathbf{B}^{n-1/2} = \left(\mathbf{B}^{n} + \mathbf{B}^{n-1}\right)/2`, and :math:`\mathbf{D}^{n} = \left(\mathbf{D}^{n+1/2} + \mathbf{D}^{n-1/2}\right)/2`.
* Compute :math:`\mathbf{E}^{n} = \alpha \mathbf{D}^{n} + \boldsymbol{\beta}\times \mathbf{B}^{n}`.
* Push :math:`\mathbf{B}^{n+1/2} = \mathbf{B}^{n-1/2} - \Delta t\left(\boldsymbol{\nabla}\times \mathbf{E}^{n}\right)`.
* Compute :math:`\mathbf{E}^{n+1/2} = \alpha \mathbf{D}^{n+1/2} + \boldsymbol{\beta}\times \mathbf{B}^{n+1/2}`.
* Push :math:`\mathbf{B}^{n+1} = \mathbf{B}^{n} - \Delta t\left(\boldsymbol{\nabla}\times \mathbf{E}^{n+1/2}\right)`.
* Compute :math:`\mathbf{B}^{n+1/2} = \left(\mathbf{B}^{n+1} + \mathbf{B}^{n}\right)/2`.
* Push the particles :math:`\mathbf{x}^{n+1/2}\to \mathbf{x}^{n+3/2}` and :math:`\mathbf{u}^{n}\to \mathbf{u}^{n+1}` using :math:`\mathbf{D}^{n+1/2}` and :math:`\mathbf{B}^{n+1/2}`.
* Deposit the current :math:`\mathbf{J}^{n+1}` using :math:`\mathbf{x}^{n+1/2}` and :math:`\mathbf{x}^{n+3/2}`.
* Compute :math:`\mathbf{J}^{n+1/2} = \left(\mathbf{J}^{n+1} + \mathbf{J}^{n}\right)/2`.
* Compute :math:`\mathbf{H}^{n+1/2} = \alpha \mathbf{B}^{n+1/2} - \boldsymbol{\beta}\times \mathbf{D}^{n+1/2}`.
* Push :math:`\mathbf{D}^{n+1} = \mathbf{D}^{n} + \Delta t\left(\boldsymbol{\nabla}\times \mathbf{H}^{n+1/2} - 4\pi \mathbf{J}^{n+1/2}\right)`.
* Compute :math:`\mathbf{H}^{n+1} = \alpha \mathbf{B}^{n+1} - \boldsymbol{\beta}\times \mathbf{D}^{n+1}`.
* Push :math:`\mathbf{D}^{n+3/2} = \mathbf{D}^{n+1/2} + \Delta t\left(\boldsymbol{\nabla}\times \mathbf{H}^{n+1} - 4\pi \mathbf{J}^{n+1}\right)`.

At the end of the time step, we have :math:`\mathbf{x}^{n+3/2}`, :math:`\mathbf{u}^{n+1}`, :math:`\mathbf{B}^{n}`, :math:`\mathbf{D}^{n+1/2}`, :math:`\mathbf{B}^{n+1}`,
:math:`\mathbf{D}^{n+3/2}`, and :math:`\mathbf{J}^{n+1}`.

.. note::
    Temporary variables are needed to store intermediate values of the fields in the Maxwell solver. They are omitted here for clarity, but they are present in the code.