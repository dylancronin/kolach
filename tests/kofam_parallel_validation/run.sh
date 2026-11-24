#!/bin/bash
#SBATCH --job-name=kolach-kofam-parallel
#SBATCH --account=PDS0325
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=8
#SBATCH --time=01:30:00
#SBATCH --output=/fs/scratch/PDS0325/Cronin/kolach/tests/kofam_parallel_validation/run-%j.log
# Split-protein parallel KOfam (anvi'o HMMer-driver style) must reproduce the
# single `hmmsearch --cpu N` tables byte for byte.
set -euo pipefail
cd /fs/scratch/PDS0325/Cronin/kolach/tests/kofam_parallel_validation
source /fs/ess/PDS0325/bioinformatic_tools/miniforge3/bin/activate kolach
export PYTHONPATH=/fs/scratch/PDS0325/Cronin/kolach/src
run() {  # name proteins database_dir reference_table
    local start=$(date +%s)
    python - "$2" "$3" "$1.tsv" <<'PY'
import argparse, sys
from kolach.methods import kofam
args = argparse.Namespace(database_dir=sys.argv[2], protein_fasta=sys.argv[1], threads=8)
with open(sys.argv[3], "w", newline="") as out:
    kofam.annotate(args, out)
PY
    echo "$1: $(( $(date +%s) - start )) s; rows $(($(wc -l < "$1.tsv") - 1)) vs reference $(($(wc -l < "$4") - 1))"
    cmp "$1.tsv" "$4" && echo "$1: IDENTICAL to reference"
}
run incubation /fs/scratch/PDS0325/Cronin/kolach-test/incubations/kolach_output/prodigal_proteins.faa \
    /fs/scratch/PDS0325/Cronin/kolach-db /fs/scratch/PDS0325/Cronin/kolach-test/incubations/kolach_output/kofam_annotations.tsv
run anvio_matched /fs/scratch/PDS0325/Cronin/kolach/tests/anvio_validation/proteins.faa \
    /fs/scratch/PDS0325/Cronin/kolach/tests/anvio_validation/matched_db \
    /fs/scratch/PDS0325/Cronin/kolach/tests/anvio_validation/matched_output/kofam_annotations.tsv
