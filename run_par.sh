#!/bin/bash
#SBATCH --job-name=ising_scaling
#SBATCH --account=plgar2026-cpu
#SBATCH --partition=plgrid
#SBATCH --exclusive
#SBATCH --nodes=1
#SBATCH --ntasks=25
#SBATCH --time=01:00:00
#SBATCH --mem=8GB
#SBATCH --output=results/scaling_%j.txt

module load python/3.11.5-gcccore-13.2.0
module load mpi4py/3.1.5-gompi-2023b
module load scipy-bundle/2023.11-gfbf-2023b
module load matplotlib/3.8.2-gfbf-2023b

export SLURM_MPI_TYPE=pmix

cd $SLURM_SUBMIT_DIR
OPTS="--L 100 --sweeps 1000 --betas 0.4 --results results/scaling.csv"

for rep in 1 2 3; do
    srun --mpi=pmix --cpu-bind=cores -n 1 python sequential.py $OPTS
    for P in 1 2 4 5 10 20 25; do
        srun --mpi=pmix --cpu-bind=cores -n $P python parallel.py $OPTS
    done
done