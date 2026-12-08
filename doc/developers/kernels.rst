#####################################
Parallel loops and reductions
#####################################

===================
Parallel loops
===================

The core of the computing workload is done inside loops that must be performed in parallel on the device.
To this end, Kokkos provides a convenient set of functions that allow to automatically parallelize loops on multiple threads.
These parallelized loops are usually called "**kernels**". The Kokkos function for parallel loops is called ``Kokkos::parallel_for``.

Here again, we follow the same conventions as in the `Idefix code <https://github.com/idefix-code/idefix>`_ and the `K-Athena code <https://gitlab.com/pgrete/kathena>`_ for the
definition of parallel loops. We define a ``zeltron_for`` function that is defined in the ``/src/utils/loop.hpp`` file, 
which can be used as follows:

.. code-block:: cpp

    // Define a parallel loop over the range [imin, imax)
    zeltron_for("1D_loop", imin, imax, KOKKOS_LAMBDA(int i) {
        // Do something with the index i
    });

    // Define a parallel loop over two indices i and j over the range [imin, imax) and [jmin, jmax)
    zeltron_for("2D_loop", imin, imax, jmin, jmax, KOKKOS_LAMBDA(int i, int j) {
        // Do something with the indices i and j
    });

    // Define a parallel loop over three indices i, j and k over the range [imin, imax), [jmin, jmax) and [kmin, kmax)
    zeltron_for("3D_loop", imin, imax, jmin, jmax, kmin, kmax, KOKKOS_LAMBDA(int i, int j, int k) {
        // Do something with the indices i, j and k
    });

.. note::

    As for the arrays, parallel loops are supported up to 4 dimensions in Zeltron++. Higher dimensional loops can be added in the ``loop.hpp`` header if needed.

Inside parallel loops, we enter the device space, meaning that we can only access and manipulate data and arrays allocated on the device (i.e., ``ZeltronArrayND<T>``).
Note however that scalar variables defined outside parallel loops are automatically captured by value and can be used inside kernels.
For example, we can access the elements of a 2D array ``array2D`` defined on the device and add a scalar as follows:

.. code-block:: cpp

    // Define a 2D array in the device space
    ZeltronArray2D<double> array2D("array2D", nx, ny);

    // Define a scalar variable outside the parallel loop
    double scalar = 1.0;

    zeltron_for("access_array2D_elements", 0, nx, 0, ny, KOKKOS_LAMBDA(int i, int j) {
        // Access the element (i,j) of the 2D array and add the scalar variable
        // The scalar variable was automatically captured by value and is thus accessible here
        double value = array2D(i,j) + scalar;
    });

.. important::

    You must avoid branching (i.e., ``if`` statements) inside parallel loops as much as possible because it significantly degrades performance.
    If branching is needed, use conditional operators (``?:``) or multiply by boolean expressions instead of ``if`` statements whenever possible,
    such that all threads execute the same instructions, as shown in the exemple below:

    .. code-block:: cpp

        // Define a 1D array in the device space
        ZeltronArray1D<double> array("array", nx);

        // Bad practice: using branching inside the parallel loop
        zeltron_for("with_branching", 0, nx, KOKKOS_LAMBDA(int i) {
            if (array(i) < 0.0) {
                array(i) = 0.0;
            }
        });

        // Good practice: using boolean conditions instead of branching
        zeltron_for("with_boolean_condition", 0, nx, KOKKOS_LAMBDA(int i) {
            bool is_negative = (array(i) < 0.0);
            array(i) = array(i) * !is_negative;
        });

===================
Atomic operations  
===================

It is sometimes necessary to access and update a variable that is shared in memory among all threads within a parallel loop.
In this case, we must use **atomic operations** to ensure that each update to the shared variable is performed safely
and correctly without race conditions between threads which are executing in parallel.
In Kokkos, atomic operations can be performed thanks to the ``Kokkos::atomic`` function.
For exemple, if we want to safely increment a shared variable ``counter`` within a parallel loop, we can do:

.. code-block:: cpp

    // Declare a counter as a Zeltron Array on the device
    ZeltronArray1D<int> counter("counter", 1);

    // Loop over all indices and increment the shared counter
    zeltron_for("increment_counter", 0, nx, KOKKOS_LAMBDA(int i) {
        // Increment the counter by 1
        Kokkos::atomic_add(&counter(0), 1);
    });

In Zeltron++, this feature is critical for particle to grid operations, most notably for the current deposition scheme, see ``src/current_deposition.hpp``.

===================
Parallel reductions
===================

If you want to perform an operation on all the elements of an array and reduce them to a single value 
(for example you want to compute the minimum, maximum or sum of all the elements of an array),
you can use a parallel reduction thanks to the Kokkos function ``Kokkos::parallel_reduce``.
As for parallel loops, we define in ``/src/utils/reduce.hpp`` a convenient shortcut function called ``zeltron_reduce``
which can be used as follows:

.. code-block:: cpp

    // Define a 1D array in the device space
    ZeltronArray1D<double> array1D("array1D", nx);

    // Define and initialize a scalar variable to store the final result of the reduction
    double sum = 0.0;

    // Loop over all indices and apply a reduction operation (in this case, a sum) to all the elements of the array
    zeltron_reduce("1D_reduction", 0, nx, KOKKOS_LAMBDA(int i, double& local_sum) {
        // Store the result in local_sum which will be reduced to the final result sum
        local_sum += array1D(i);
    }, sum);
