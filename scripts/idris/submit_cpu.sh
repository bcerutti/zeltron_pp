#!/bin/bash
#SBATCH --job-name=zeltron            # job name
#SBATCH -A qiu@cpu                    # Select CPU config
#SBATCH --nodes=1                     # Total number of nodes
#SBATCH --ntasks-per-node=40          # Number of MPI process per node
#SBATCH --hint=nomultithread          # hyperthreading disabled
#SBATCH --qos=qos_cpu-dev             # define the type of queue dev, qos_cpu-t3 (default), or qos_gpu-t4
#SBATCH --time=00:05:00               # maximum execution time requested (HH:MM:SS)
#SBATCH --output=zeltron%j.out        # name of the output file
#SBATCH --error=zeltron%j.err         # name of the error file

# Move into the submission directory
cd ${SLURM_SUBMIT_DIR}

# Execution of the code
srun ../build/zeltron
