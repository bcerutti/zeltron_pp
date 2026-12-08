##############################
Configuration and execution
##############################

In this page, we will review how to configure the code with ``script_run`` and CMake, and how to run the code on your local machine and on supercomputers.

=====================
Configure with CMake
=====================

CMake is designed to generate the appropriate Makefile depending on how you want to execute the code.
The current options available are:

* ``-DKokkos_ENABLE_CUDA=ON``: Enables the CUDA backend of Kokkos to run on NVIDIA GPUs. 
   This option can be combined with the MPI option to run the code on multiple GPUs.

* ``-DKokkos_ENABLE_HIP=ON``: Enables the HIP backend of Kokkos to run on AMD GPUs.
   This option can be combined with the MPI option to run the code on multiple GPUs.

* ``-DZeltron_MPI=ON``: Enables the MPI parallelization of the code. 
   It is used to run the code on an arbitrary number of processes. 
   This command can be combined with the CUDA or the HIP options to run the code on multiple GPUs. 
   This assumes that you have CUDA- or HIP-aware MPI configured on your system.

* ``-DKokkos_ENABLE_OPENMP=ON``: Enables the OpenMP parallelization of the code.
   It is used to run the code on a single node with multiple CPU cores. It can also be combined with MPI to run hybrid MPI+OpenMP simulations.

* ``-DKokkos_ARCH_{your_architecture}=ON``: Enables the Kokkos backend for the specified architecture. 
   Replace ``{your_architecture}`` with the appropriate architecture flag for your system,
   for instance ``HOPPER90`` for NVIDIA H100 GPUs or ``AMD_GFX90A`` for AMD MI250X GPUs.
   Note that this option is required only if CMake cannot automatically detect your architecture.

===============================================
Run on your machine with ``script_run``
===============================================

``script_run`` is a convenient Bash script that allows you to build, configure, and run Zeltron++ with a single command on your machine.
To use it, simply type ``./script_run`` in the ``zeltron_pp/run`` directory.
By default, it will go through the following steps in this order:

* Clean all temporary files and data from previous runs by executing the ``clean`` script.
* Generate the Makefile with CMake for a serial execution on CPUs.
* Compile the code with 8 parallel jobs.
* Execute the code.

To activate the CMake options described in the previous section, you can use the following flags:

* ``--cuda``: Enables the CUDA backend of Kokkos to run on NVIDIA GPUs.
* ``--hip``: Enables the HIP backend of Kokkos to run on AMD GPUs
* ``--mpi``: Enables the MPI parallelization of the code.
* ``--openmp``: Enables the OpenMP parallelization of the code.

These options can be combined, for instance 

.. code-block:: bash

    ./script_run --cuda --mpi
    
will run the code on multiple NVIDIA GPUs with MPI parallelization.

You can also specify the number of MPI processes with the ``--np`` option, for instance

.. code-block:: bash

    ./script_run --cuda --mpi --np 4

will run the code on 4 MPI processes, each using one NVIDIA GPU. The default number of MPI processes is 8.

If you want to apply a specific step, you can use the following flags:

.. code-block:: bash

    ./script_run --clean      # clean temporary files and data
    ./script_run --config     # generate the Makefile with CMake
    ./script_run --make       # compile the code
    ./script_run --exe        # execute the code

As for the configuration options, you can combine these flags with the CMake options, for instance

.. code-block:: bash

    ./script_run --make --exe

will recompile the code and execute it without cleaning or reconfiguring it. 
If you have just changed the input file and want to execute the code without recompiling, you can run

.. code-block:: bash

    ./script_run --exe

.. tip::
    To see all the available options, type in your terminal:

    .. code-block:: bash

        ./script_run --help

================================
Run on a supercomputer
================================

Each computing center has its own job scheduler and its own way to submit jobs, so please always refer to their documentation.
For illustrative purposes, we provide here scripts to run Zeltron++ on the Adastra supercomputer at CINES,
and on the Jean-Zay supercomputer at IDRIS. They are located in the ``zeltron_pp/scripts/cines`` and ``zeltron_pp/scripts/idris`` directories, respectively.
Copy the scripts into the working directory, ``zeltron_pp/run``, and modify them according to your needs.

Adastra AMD MI250X GPUs partition
----------------------------------

The recommended modules to load are the following:

.. code-block:: bash

    # Load modules                                                                  
    module load cpe/25.09
    module load craype-accel-amd-gfx90a craype-x86-trento
    module load PrgEnv-cray
    module load amd-mixed
    module load python

The job submission script ``submit_mi250.sh`` should look like the following:

.. code-block:: bash

    #!/bin/bash
    #SBATCH --account=your_account_number     # account number to charge the job
    #SBATCH --job-name="zeltron"              # job name
    #SBATCH --constraint=MI250                # use the AMD MI250X GPUs partition
    #SBATCH --nodes=1                         # number of nodes requested
    #SBATCH --exclusive                       # exclusive access to the node
    #SBATCH --ntasks-per-node=8               # number of MPI tasks per node (8 for MI250X)
    #SBATCH --cpus-per-task=8                 # number of CPU cores per MPI task (8 for MI250X)
    #SBATCH --threads-per-core=1              # number of threads per CPU core (1 for MI250X)
    #SBATCH --gpus-per-node=8                 # number of GPUs per node (8 for MI250X)
    #SBATCH --gpus-per-task=1                 # number of GPUs per MPI task (1 for MI250X)
    #SBATCH --time=00:05:00                   # maximum execution time requested (HH:MM:SS)
    #SBATCH --output=zeltron%j.out            # name of the output file
    #SBATCH --error=zeltron%j.err             # name of the error file

    # Enable GPU aware MPI 
    export MPICH_GPU_SUPPORT_ENABLED=1

    # Execution of the code
    srun --gpu-bind=closest ../build/zeltron

Once this is configured, you can run the ``script_run_mi250`` script in your working directory.
It will clean, configure, compile and submit the job to the queue.
The available options are:

.. code-block:: bash

    ./script_run_mi250 --clean      # clean temporary files and data
    ./script_run_mi250 --config     # generate the Makefile with CMake
    ./script_run_mi250 --make       # compile the code
    ./script_run_mi250 --submit     # submit the job to the queue

You can also specify the number of submitted jobs that will be executed with a dependency 
(i.e., the next job will start only when the previous one has finished)
with the ``--njobs`` option, for instance

.. code-block:: bash

    ./script_run_mi250 --njobs 4 # submit 4 jobs in the queue with a dependency

.. note::
    If you execute the script without any option, ``./script_run_mi250``, it will apply all the steps and submit a single job to the queue.

.. tip::
    You will also find submission scripts for the MI300 GPU partition as well as the Genoa CPU partition in the ``zeltron_pp/scripts/idris`` directory.

Jean-Zay NVIDIA H100 GPUs partition
------------------------------------

On the Jean-Zay H100 partition, these modules should be loaded:

.. code-block:: bash

    # Load modules                                                                  
    module load arch/h100
    module load nvidia-compilers/25.1
    module load cuda/12.8.0
    module load openmpi/4.1.5-cuda
    module load cmake
    module load python

The job submission script ``submit_h100.sh`` should look like this:

.. code-block:: bash

    #!/bin/bash
    #SBATCH --job-name=zeltron            # job name
    #SBATCH -A qiu@h100                   # Select H100 config
    #SBATCH -C h100                       # use of the gpu_p6 partition (GPU H100 80 Go)
    #SBATCH --ntasks=4                    # total number of MPI tasks
    #SBATCH --ntasks-per-node=4           # with 4 tasks per node (= number of GPUs here)
    #SBATCH --gres=gpu:4                  # number of GPUs per node (max 4 with H100)
    #SBATCH --cpus-per-task=24            # number of CPUs per task for gpu_p6 (1/4 of the CPUs of the 4-GPU H100 node)
    #SBATCH --hint=nomultithread          # hyperthreading disabled
    #SBATCH --qos=qos_gpu_h100-dev        # define the type of queue dev, qos_gpu-t3 (default), or qos_gpu-t4
    #SBATCH --time=00:05:00               # maximum execution time requested (HH:MM:SS)
    #SBATCH --output=zeltron%j.out        # name of the output file
    #SBATCH --error=zeltron%j.err         # name of the error file
    
    # Execution of the code
    srun ../build/zeltron

Similarly to the Adastra case, you can run the ``script_run_h100`` script in your working directory
for building, compiling, and submitting your job to the queue (see the Adastra case above).

.. tip::
    You can include the loading of the required modules in your job submission script. 
    Another option is to include them in your ``.bash_profile`` or ``.bashrc`` file, 
    so that they are loaded automatically each time you log in to the supercomputer.

.. tip::
    In the ``zeltron_pp/scripts/idris`` directory, you will also find examples of submission scripts for 
    the V100 and A100 GPU partitions, as well as the CPU partition of the Jean-Zay supercomputer.