#!/bin/bash
#SBATCH --job-name=zeltron            # job name
#SBATCH -A qiu@a100                   # Select A100 config
#SBATCH -C a100                       # use of the gpu_p5 partition (GPU A100 80 Go)
#SBATCH --ntasks=8                    # total number of MPI tasks
#SBATCH --ntasks-per-node=8           # with 8 tasks per node (= number of GPUs here)
#SBATCH --gres=gpu:8                  # number of GPUs per node (max 8 with A100)
#SBATCH --cpus-per-task=8             # number of CPUs per task
#SBATCH --hint=nomultithread          # hyperthreading disabled
#SBATCH --qos=qos_gpu_a100-dev        # define the type of queue dev, qos_gpu-t3 (default), or qos_gpu-t4
#SBATCH --time=00:05:00               # maximum execution time requested (HH:MM:SS)
#SBATCH --output=zeltron%j.out        # name of the output file
#SBATCH --error=zeltron%j.err         # name of the error file

# Execution of the code
srun ../build/zeltron
