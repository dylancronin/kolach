#!/bin/bash
#SBATCH --job-name=kolach-viewer-anvio
#SBATCH --account=PDS0325
#SBATCH --cpus-per-task=2
#SBATCH --time=02:00:00
#SBATCH --output=logs/%x-%j.log
#
# Draw every KEGG map with anvi'o's anvi-draw-kegg-pathways for two KO sets of
# the anvi'o validation genome, recording what anvi'o colours (draw_anvio.py):
#   accepted              kolach accepted_ko
#   accepted_alternative  kolach accepted_ko + alternative_kos
# Each contigs.db is a copy of tests/anvio_validation/contigs.db whose only
# functions are kolach's calls imported as the KOfam source (prepare.py writes
# the tables). The two runs are independent and single-threaded.
#
# Submit from this directory after `python prepare.py` (kolach env):
#   mkdir -p logs && sbatch run_anvio.sh
set -euo pipefail
HERE=/fs/scratch/PDS0325/Cronin/kolach/tests/pathway_viewer_validation
source /fs/ess/PDS0325/bioinformatic_tools/miniforge3/bin/activate anvio-9
cd "$HERE/output"
for set in accepted accepted_alternative; do
    cp ../../anvio_validation/contigs.db "contigs_$set.db"
    anvi-import-functions -c "contigs_$set.db" -i "functions_$set.tsv" --drop-previous-annotations
done
for set in accepted accepted_alternative; do
    python ../draw_anvio.py "contigs_$set.db" "anvio_$set" "anvio_$set.json" > "anvio_$set.log" 2>&1 &
done
wait
