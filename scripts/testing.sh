#!/bin/bash -l
#SBATCH --job-name=ohrw_chips_plotting
#SBATCH --output=/scratch/mwaeor/ohrw/python.out
#SBATCH --output=/scratch/mwaeor/ohrw/chips.out
#SBATCH --nodes=1
#SBATCH --ntasks-per-node=40
#SBATCH --time=12:00:00
#SBATCH --partition=mwa-gpu
#SBATCH --account=mwaeor-gpu
#SBATCH --export=NONE
#SBATCH --gres=gpu:8

cd /scratch/mwaeor/ohrw/phd-programs || exit

echo "Running ./scripts/chips-testing.py"
./scripts/chips-testing.py
