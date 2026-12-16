#!/bin/bash
# SBATCH --job-name=ohrw_chips_plotting
# SBATCH --output=/scratch/mwaeor/ohrw/python.out
# SBATCH --nodes=1
# SBATCH --ntasks-per-node=1
# SBATCH --time=12:00:00
# SBATCH --partition=mwa
# SBATCH --account=mwaeor
# SBATCH --export=NONE

echo "Running ./scripts/chips-testing.py"
./scripts/chips-testing.py
