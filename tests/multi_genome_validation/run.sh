#!/bin/bash
#SBATCH --job-name=kolach-multi-genome
#SBATCH --account=PDS0325
#SBATCH --cpus-per-task=8
#SBATCH --time=02:30:00
#SBATCH --array=0-6
#SBATCH --output=logs/%x-%A_%a.log
#
# Multi-genome annotate must give each genome exactly the results of a run on
# that FASTA alone. Each array task is one `kolach annotate` run: the inputs
# together, or one FASTA alone, with the same settings. When all have
# finished, `python compare.py output` checks the outputs byte for byte.
#   protein inputs: kofam, eggnog (fast), deepkoala, dbcan; mag_c reuses mag_a's gene IDs
#   genome inputs:  pprodigal, then kofam, eggnog (fast), deepkoala, dbcan, pathways,
#                   GraftM and specialisation with the module matrix
# (--dbcan-keep-raw is not covered: dbcan_metadata.json names dbCAN's random temp directory.)
#
# Submit from this directory: mkdir -p logs && sbatch run.sh
set -euo pipefail
HERE=/fs/scratch/PDS0325/Cronin/kolach/tests/multi_genome_validation
REPO=$(cd "$HERE/../.." && pwd)
source /fs/ess/PDS0325/bioinformatic_tools/miniforge3/bin/activate kolach
# The shared env has no polars; use the validation user base (see AGENTS.md).
export PYTHONUSERBASE=$REPO/tests/polars_migration_validation/userbase PYTHONPATH=$REPO/src
THREADS=${SLURM_CPUS_PER_TASK:-8}
DB=$HERE/db
IN=$HERE/inputs
protein=(-D "$DB" -d kofam eggnog deepkoala dbcan -s fast -B 2 -v cpu -t "$THREADS")
genome=(-D "$DB" -d kofam eggnog deepkoala dbcan -s fast -B 2 -v cpu -P -S -W -t "$THREADS")

case "${SLURM_ARRAY_TASK_ID:?run as an array task}" in
    0) run=proteins_together;     input=(-p "$IN/proteins");               options=("${protein[@]}") ;;
    1) run=proteins_alone/mag_a;  input=(-p "$IN/proteins/mag_a.faa");     options=("${protein[@]}") ;;
    2) run=proteins_alone/mag_b;  input=(-p "$IN/proteins/mag_b.faa.gz");  options=("${protein[@]}") ;;
    3) run=proteins_alone/mag_c;  input=(-p "$IN/proteins/mag_c.faa");     options=("${protein[@]}") ;;
    4) run=genomes_together;      input=(-g "$IN/genomes");                options=("${genome[@]}") ;;
    5) run=genomes_alone/bin1;    input=(-g "$IN/genomes/bin1.fna");       options=("${genome[@]}") ;;
    6) run=genomes_alone/bin2;    input=(-g "$IN/genomes/bin2.fna");       options=("${genome[@]}") ;;
esac
OUT=$HERE/output/$run
rm -rf "$OUT"
mkdir -p "$OUT"
# Snakemake keeps its state (and lock) in the working directory, so each task uses its own.
cd "$OUT"
exec python -m kolach.cli annotate "${input[@]}" -o "$OUT" "${options[@]}"
