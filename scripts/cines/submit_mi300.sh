#!/bin/bash
#SBATCH --account=your_account_number     # account number to charge the job
#SBATCH --job-name="zeltron"              # job name
#SBATCH --constraint=MI300                # use the AMD MI300A GPUs partition
#SBATCH --nodes=1                         # number of nodes requested
#SBATCH --exclusive                       # exclusive access to the node
#SBATCH --ntasks-per-node=4               # number of MPI tasks per node (4 for MI300A)
#SBATCH --cpus-per-task=24                # number of CPU cores per MPI task (24 for MI300A)
#SBATCH --threads-per-core=1              # number of threads per CPU core (1 for MI300A)
#SBATCH --gpus-per-node=4                 # number of GPUs per node (4 for MI300A)
#SBATCH --gpus-per-task=1                 # number of GPUs per MPI task (1 for MI300A)
#SBATCH --time=00:02:00                   # maximum execution time requested (HH:MM:SS)
#SBATCH --output=zeltron%j.out            # name of the output file
#SBATCH --error=zeltron%j.err             # name of the error file

# Enable GPU aware MPI                                                                                                                                                                       
export MPICH_GPU_SUPPORT_ENABLED=1                                                                                                          

# Nécessaire sur MI300A (architecture APU à mémoire unifiée)                                                                                                                                
export HSA_XNACK=1

# If you used unified memory (HSA_XNACK=1), also define:
export MPICH_GPU_MANAGED_MEMORY_SUPPORT_ENABLED=1

# Execution of the code
srun --gpu-bind=closest ../build/zeltron
