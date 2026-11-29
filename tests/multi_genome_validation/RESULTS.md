# Multi-genome annotate: results alone vs together

Requirement: a genome's results must not depend on which other genomes are
annotated with it. `run.sh` (Slurm array 57961018, 2026-11-27, 8 CPUs per
task) ran `kolach annotate` on the inputs together and on each FASTA alone with
the same settings; `python compare.py output` compared them (`compare_output.txt`).

| Mode | Genomes | Steps | Files compared | Differences |
|---|---|---|---|---|
| proteins | mag_a, mag_b (gzipped), mag_c (reuses mag_a's gene IDs) | KOfam, eggNOG (fast), DeepKOALA (CPU), dbCAN, integration | 18 | 0 |
| genomes | bin1, bin2 (2 contigs each) | pprodigal, KOfam, eggNOG (fast), DeepKOALA, dbCAN, pathways (`-P`), GraftM, specialisation, module matrix (`-S -W`) | 36 | 0 |

Checked, all with no differences:
- Every file of each solo run exists in the together run's `genomes/<name>/`
  with identical bytes (the specialisation metadata JSON after mapping the run
  directory paths; GraftM's `.log` only for existence).
- The combined `kolach_annotations.tsv` and `kolach_evidence.tsv` equal the
  per-genome tables concatenated with `<genome>__` prefixed gene IDs, byte for
  byte; `kolach_gene_genome_map.tsv` matches; the combined specialisation
  tables are the per-genome tables concatenated.
- The together run's top level holds only the combined tables; `genomes/`
  holds exactly the input genomes.
- Every `kolach_run.json` lists every output, with matching SHA-256.

The comparison itself was checked on copies: changing one KOfam value in a
per-genome table, deleting a combined row, or adding a stray top-level file are
each reported.

Not covered: `--dbcan-keep-raw` (its `dbcan_metadata.json` names dbCAN's random
temp directory), GPU DeepKOALA, eggNOG mmseqs mode, and `--executor slurm`
(each genome's steps as separate jobs; the same rules run either way).

Inputs are 30-protein subsets of the anvi'o validation genome and 2-contig
subsets of its contigs. Databases: the shared `kolach-db` (KOfam, eggNOG 7.0.0,
DeepKOALA 202608, dbCAN db_v5-2-9, GraftM packages v1), symlinked into `db/`,
with a `kegg_modules.json` fetched into `db/` on 2026-11-27 (583 modules).
