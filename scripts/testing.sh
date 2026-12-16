#!/bin/bash -l
# SBATCH --job-name=ohrw_chips_plotting
# SBATCH --output=/scratch/mwaeor/ohrw/python.out
# SBATCH --nodes=1
# SBATCH --ntasks-per-node=1
# SBATCH --time=12:00:00
# SBATCH --partition=mwa
# SBATCH --account=mwaeor
# SBATCH --export=NONE

cd /scratch/mwaeor/ohrw/phd-programs || exit

echo "Running ./scripts/chips-testing.py"
/scratch/mwaeor/ohrw/phd-programs/scripts/chips-testing.py
