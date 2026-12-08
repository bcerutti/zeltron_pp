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
#SBATCH --time=00:02:00                   # maximum execution time requested (HH:MM:SS)
#SBATCH --output=zeltron%j.out            # name of the output file
#SBATCH --error=zeltron%j.err             # name of the error file

# Enable GPU aware MPI 
export MPICH_GPU_SUPPORT_ENABLED=1

# Execution of the code
srun --gpu-bind=closest ../build/zeltron
