#!/bin/bash
#SBATCH --job-name=kolach-kofam-verify
#SBATCH --account=PDS0325
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=8
#SBATCH --time=01:00:00
#SBATCH --output=/fs/scratch/PDS0325/Cronin/kolach/tests/kofam_pyhmmer_benchmark/verify-%j.log
# kolach's own kofam.annotate (pyhmmer) must reproduce the hmmsearch-era tables byte for byte.
set -euo pipefail
cd /fs/scratch/PDS0325/Cronin/kolach/tests/kofam_pyhmmer_benchmark
source /fs/ess/PDS0325/bioinformatic_tools/miniforge3/bin/activate kolach
export PYTHONPATH=/fs/scratch/PDS0325/Cronin/kolach/src
INC=/fs/scratch/PDS0325/Cronin/kolach-test/incubations/kolach_output
ANV=/fs/scratch/PDS0325/Cronin/kolach/tests/anvio_validation
run() {  # name proteins database_dir reference
    local start=$(date +%s)
    /usr/bin/time -f "$1: peak RSS %M KB" python - "$2" "$3" "kolach_$1.tsv" <<'PY'
import argparse, sys
from kolach.methods import kofam
with open(sys.argv[3], "w", newline="") as out:
    kofam.annotate(argparse.Namespace(database_dir=sys.argv[2], protein_fasta=sys.argv[1], threads=8), out)
PY
    echo "$1: wall $(( $(date +%s) - start )) s"
    cmp "kolach_$1.tsv" "$4" && echo "$1: IDENTICAL to reference"
}
run incubation "$INC/prodigal_proteins.faa" /fs/scratch/PDS0325/Cronin/kolach-db "$INC/kofam_annotations.tsv"
run anvio_matched "$ANV/proteins.faa" "$ANV/matched_db" "$ANV/matched_output/kofam_annotations.tsv"
