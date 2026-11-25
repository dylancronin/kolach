#!/bin/bash
#SBATCH --account=PDS0325
#SBATCH --job-name=kolach-integrate-benchmark
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=16G
#SBATCH --time=02:00:00
#SBATCH --output=/fs/scratch/PDS0325/Cronin/kolach/tests/polars_integrate_validation/slurm-%j.out
# Output comparison of every case, then timing and peak memory of the
# reference (pandas) and the rewrite (polars, the allocation's 4 threads),
# alternating in fresh processes on this one allocation.
set -euo pipefail
cd /fs/scratch/PDS0325/Cronin/kolach/tests/polars_integrate_validation
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
PYTHON=/fs/ess/PDS0325/bioinformatic_tools/miniforge3/envs/kolach/bin/python
export PYTHONUSERBASE=$PWD/../polars_migration_validation/userbase
WORKERS=4 "$PYTHON" compare_outputs.py | tail -1
exec "$PYTHON" benchmark.py --repeats "${REPEATS:-5}" --scales ${SCALES:-1 4 10}
