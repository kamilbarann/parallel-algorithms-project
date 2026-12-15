#!/bin/bash
#SBATCH --job-name=xy_scaling
#SBATCH --account=plgar2026-cpu
#SBATCH --partition=plgrid
#SBATCH --exclusive
#SBATCH --nodes=1
# SLURM nie czyta config.py, musi być równe max(config.PROCESSES)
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

L=$(python -c "import config; print(config.SCALING_L)")
SWEEPS=$(python -c "import config; print(config.SCALING_SWEEPS)")
BETA=$(python -c "import config; print(config.SCALING_BETA)")
REPEATS=$(python -c "import config; print(config.REPEATS)")
PROCS=$(python -c "import config; print(*config.PROCESSES)")

# bez termalizacji i strojenia, żeby każdy przebieg robił tę samą pracę
OPTS="--L $L --therm-sweeps 0 --measure-sweeps $SWEEPS --betas $BETA --no-tune --results results/scaling.csv"

for rep in $(seq 1 $REPEATS); do
    srun --mpi=pmix --cpu-bind=cores -n 1 python sequential.py $OPTS
    for P in $PROCS; do
        srun --mpi=pmix --cpu-bind=cores -n $P python parallel.py $OPTS
    done
done
