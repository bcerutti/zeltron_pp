#!/bin/bash

#SBATCH --account=your_account_number
#SBATCH --job-name="zeltron"
#SBATCH --constraint=GENOA
#SBATCH --nodes=1
#SBATCH --ntasks-per-node=192
#SBATCH --exclusive
#SBATCH --time=00:20:00
#SBATCH --output=zeltron%j.out
#SBATCH --error=zeltron%j.err

# Execution of the code
srun ../build/zeltron
