##############################
Zeltron arrays
##############################

Zeltron arrays are the main data structures used in Zeltron++.
They are defined as multidimensional ``Kokkos::View`` objects, which are provided by the Kokkos library.
They can be both defined in the host space and in the device space, depending on where they are needed.
In practice, most arrays are allocated in the device space where the main computation workload is performed.
As we will see later on, they are used to store the electromagnetic fields, the current densities and the list of particles, among other things.

Zeltron arrays are defined in the ``/src/utils/arrays.hpp`` file as C++ templates and aliases of ``Kokkos::View`` objects.
We adopt the same naming convention as in the `Idefix code <https://github.com/idefix-code/idefix>`_ and the `K-Athena code <https://gitlab.com/pgrete/kathena>`_
where the name explicitly indicates the dimensions of the array, as follows:

.. code-block:: cpp

    ZeltronArray1D<T>
    ZeltronArray2D<T>
    ZeltronArray3D<T>

for an array defined in the device space, and 

.. code-block:: cpp

    ZeltronHostArray1D<T>
    ZeltronHostArray2D<T>
    ZeltronHostArray3D<T>

for an array allocated in the host space. 
The type of the elements contained in the array is defined by the template parameter ``T``, which can be any valid C++ type, such as ``int``, ``double``, ``float``.
For example, we can declare and initialize arrays that will contain numbers defined as ``double`` as follows:

.. code-block:: cpp

    // Declare a 2D array in the device space
    ZeltronArray2D<double> array2D("array2D", nx, ny);

    // Declare a 2D array in the host space
    ZeltronHostArray2D<double> host_array2D("host_array2D", nx, ny);

where ``nx`` and ``ny`` are positive integers representing the number of elements in the x and y directions, respectively.

.. note::

    Arrays up to 4 dimensions are supported in Zeltron++. Higher dimensional arrays can be added in the ``arrays.hpp`` header if needed.

It is sometimes necessary to make explicit copies of arrays between the host and device spaces.
To do so, you can use the ``Kokkos::deep_copy`` function, as follows:

.. code-block:: cpp

    // Copy the contents of a 2D array from the device space to the host space
    Kokkos::deep_copy(host_array2D, array2D);

.. tip::

    Since GPUs cannot write data to disk, you need to first copy the data to the host space before the CPU can write it to disk.