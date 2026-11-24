#!/bin/bash
#SBATCH --job-name=kolach-kofam-pyhmmer
#SBATCH --account=PDS0325
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=8
#SBATCH --time=02:00:00
#SBATCH --output=/fs/scratch/PDS0325/Cronin/kolach/tests/kofam_pyhmmer_benchmark/run-%j.log
# pyhmmer KOfam search (profiles shared across threads, read once) vs the tables
# kolach's hmmsearch code produced; outputs must be byte-identical.
set -euo pipefail
cd /fs/scratch/PDS0325/Cronin/kolach/tests/kofam_pyhmmer_benchmark
source /fs/ess/PDS0325/bioinformatic_tools/miniforge3/bin/activate kolach
export PYTHONPATH=/fs/scratch/PDS0325/Cronin/kolach/src
INC=/fs/scratch/PDS0325/Cronin/kolach-test/incubations/kolach_output
ANV=/fs/scratch/PDS0325/Cronin/kolach/tests/anvio_validation
DB=/fs/scratch/PDS0325/Cronin/kolach-db/kofam
timed() {  # name reference command...
    local name=$1 ref=$2; shift 2
    local start=$(date +%s)
    /usr/bin/time -f "$name: peak RSS %M KB" "$@"
    echo "$name: wall $(( $(date +%s) - start )) s"
    cmp "$name.tsv" "$ref" && echo "$name: IDENTICAL to reference"
}
timed incubation_text "$INC/kofam_annotations.tsv" \
    python bench.py "$INC/prodigal_proteins.faa" "$DB" incubation_text.tsv 8 text
timed anvio_matched_text "$ANV/matched_output/kofam_annotations.tsv" \
    python bench.py "$ANV/proteins.faa" "$ANV/matched_db/kofam" anvio_matched_text.tsv 8 text
# Pressed copy of the shared profiles (the shared database is left untouched).
mkdir -p pressed && ln -sf "$DB/profiles.hmm" pressed/profiles.hmm
start=$(date +%s); hmmpress -f pressed/profiles.hmm > /dev/null
echo "hmmpress: $(( $(date +%s) - start )) s; $(du -shL pressed | cut -f1) (includes the 7.3 GB symlink target)"
du -sh pressed/profiles.hmm.h3*
timed incubation_pressed "$INC/kofam_annotations.tsv" \
    python bench.py "$INC/prodigal_proteins.faa" "$DB" incubation_pressed.tsv 8 pressed pressed/profiles.hmm
