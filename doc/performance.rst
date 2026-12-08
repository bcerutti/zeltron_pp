##############################
Performance
##############################

The following performance analysis was conducted on a 3D Cartesian box uniformly filled with a thermal plasma
(i.e., using the ``custom`` setup). It is measured in terms of the number of particles pushed per second per device (left panel)
or per MPI rank (right panel). The latter is useful for assessing the conversion factor between CPU and GPU performance
for computing allocations proposals.

.. list-table::
   :widths: 50 50

   * - .. figure:: _static/images/fig_device_perf.png
          :width: 100%

     - .. figure:: _static/images/fig_MPI_rank_perf.png
          :width: 100%

Performance depends on the simulation dimensionality. For instance, performance on a MI250x GPU varies as:

    - 1D: 1   ns/particle/GPU
    - 2D: 1.4 ns/particle/GPU
    - 3D: 2.5 ns/particle/GPU

Moreover, the GRPIC implementation is about 1.7 slower than the standard PIC implementation.

Another important aspect of performance is how Zeltron++ scales with the number of MPI ranks, as shown in the weak scaling test below
where the full domain size grows in proportion to the number of MPI ranks. Perfect scaling is shown by the dashed line.
Near-perfect weak scaling is shown up to 256 nodes, corresponding to 1024 MI250x GPUs on the CINES-Adastra supercomputer,
and to 32,768 CPU cores on the Rome-TGCC supercomputer.

.. figure:: _static/images/fig_weak.png
   :width: 60%
   :align: center

