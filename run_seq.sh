#!/bin/bash
#SBATCH --job-name=xy_seq
#SBATCH --account=plgar2026-cpu
#SBATCH --partition=plgrid
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --time=08:00:00
#SBATCH --mem=4GB
#SBATCH --output=results/seq_%j.txt

module load python/3.11.5-gcccore-13.2.0
module load mpi4py/3.1.5-gompi-2023b
module load scipy-bundle/2023.11-gfbf-2023b
module load matplotlib/3.8.2-gfbf-2023b

cd $SLURM_SUBMIT_DIR

# beta, liczba zamiatań i strojenie domyślnie z config.py
SIZES=$(python -c "import config; print(*config.LATTICE_SIZES)")

for L in $SIZES; do
    python sequential.py --L $L --snapshot-every 1000 --save-image \
        --results results/seq.csv
done
