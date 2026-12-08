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
