#!/bin/bash
#SBATCH --job-name=zeltron            # job name
#SBATCH -A qiu@v100                   # Select V100 config
#SBATCH -C v100-32g                   # use of the gpu_p3 partition (GPU V100 32 Go)
#SBATCH --ntasks=4                    # total number of MPI tasks
#SBATCH --ntasks-per-node=4           # with 4 tasks per node (= number of GPUs here)
#SBATCH --gres=gpu:4                  # number of GPUs per node (max 4 with V100)
#SBATCH --cpus-per-task=10            # number of CPUs per task
#SBATCH --hint=nomultithread          # hyperthreading disabled
#SBATCH --qos=qos_gpu-dev             # define the type of queue dev, qos_gpu-t3 (default), or qos_gpu-t4
#SBATCH --time=00:05:00               # maximum execution time requested (HH:MM:SS)
#SBATCH --output=zeltron%j.out        # name of the output file
#SBATCH --error=zeltron%j.err         # name of the error file

# Execution of the code
srun ../build/zeltron
