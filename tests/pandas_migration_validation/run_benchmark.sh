#!/bin/bash
#SBATCH --account=PDS0325
#SBATCH --job-name=kolach-pandas-benchmark
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=14G
#SBATCH --time=01:00:00
#SBATCH --output=/fs/scratch/PDS0325/Cronin/kolach/tests/pandas_migration_validation/slurm-%j.out
# Baseline and candidate alternate in fresh processes on this one allocation.
set -euo pipefail
cd /fs/scratch/PDS0325/Cronin/kolach/tests/pandas_migration_validation
source /fs/ess/PDS0325/bioinformatic_tools/miniforge3/bin/activate kolach
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
if [ -z "${TASKS:-}" ]; then python parity.py; fi
exec python benchmark.py --repeats "${REPEATS:-5}" ${TASKS:+--tasks $TASKS}
