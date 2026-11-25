#!/bin/bash
#SBATCH --account=PDS0325
#SBATCH --job-name=kolach-polars-benchmark
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=14G
#SBATCH --time=02:00:00
#SBATCH --output=/fs/scratch/PDS0325/Cronin/kolach/tests/polars_migration_validation/slurm-%j.out
# All implementations alternate in fresh processes on this one allocation.
# pandas, numpy and the original code are single-threaded; `polars` uses the
# allocation's CPUs and `polars-1thread` sets POLARS_MAX_THREADS=1.
set -euo pipefail
cd /fs/scratch/PDS0325/Cronin/kolach/tests/polars_migration_validation
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
PYTHON=/fs/ess/PDS0325/bioinformatic_tools/miniforge3/envs/kolach/bin/python
export PYTHONUSERBASE=$PWD/userbase
if [ -z "${TASKS:-}" ]; then
  "$PYTHON" parity.py
  # The full unit suite on the polars tree (also the Snakemake tests, which need PYTHONUSERBASE).
  (cd candidate && PATH=/fs/ess/PDS0325/bioinformatic_tools/miniforge3/envs/kolach/bin:$PATH PYTHONPATH=$PWD/src \
     "$PYTHON" -m unittest discover -s tests 2>&1 | tail -3)
fi
exec "$PYTHON" benchmark.py --repeats "${REPEATS:-5}" ${TASKS:+--tasks $TASKS}
