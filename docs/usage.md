# Usage

This guide walks through every `kolach` workflow in detail. For a complete list of every flag, default, and choice, see the [CLI Reference](cli-reference.md).

> **Tip:** Set `export KOLACH_DB=/path/to/databases` to avoid repeating `--database-dir` on every command.

Place global logging flags before the subcommand. For example, `kolach --quiet pathway` suppresses Kolach progress messages and keeps warnings and errors. Use `kolach --debug annotate` to log the commands Kolach runs. Kolach writes logs to stderr so output such as `kolach check --json` stays readable on stdout. Snakemake and external tools can still emit their own messages.

## 1. Download Databases

```bash
kolach download --database-dir /path/to/databases --databases kofam deepkoala eggnog
```

Optional download flags:

- `-r/--deepkoala-release`: Model release tag (`latest` or release tag like `202608`, default: `latest`). `latest` is resolved against GenomeNet on every run, so re-running the download picks up newly published models.
- `-M/--eggnog-mmseqs`: Also download and verify the eggNOG MMseqs2 database (requires `eggnog` in `--databases`; needed for `annotate --eggnog-mode mmseqs`). Default eggNOG downloads fetch only the DIAMOND database.
- `-K/--refresh-kegg`: Re-download the KEGG Orthology hierarchy, module cache and map cache even if present. With no `--databases`, only these three files are fetched. A failed refresh keeps the existing files. Use it also to repair an empty or corrupt `ko00001.json`, which an ordinary download treats as present, or to add `kegg_maps.json` to a database directory downloaded before the pathway viewer existed.
- `-n/--dry-run`: Preview the download plan without downloading any files.

The KEGG Orthology hierarchy (`ko00001.json`) used by `--add-pathways`, the KEGG module cache (`kegg_modules.json`) used by `--add-specialisations` and the KEGG map cache (`kegg_maps.json`, about 20 MB, a few minutes to fetch) used by `kolach report` are downloaded alongside the selected databases when missing, so annotation runs do not need network access. Existing copies are reused; refresh them with:

```bash
kolach download --database-dir /path/to/databases --refresh-kegg
```

For CAZyme annotation (`dbcan`) and metabolic specialisation (`dbcan`, `graftm`), include those databases in `--databases`; see [dbCAN / CAZy Annotation](dbcan.md) and [Metabolic Specialisation](specialisation.md).

---

## 2. Annotate Proteins or Genomes

```bash
kolach annotate \
    --protein-fasta proteins.faa \
    --database-dir /path/to/databases \
    --output-dir kolach_output \
    --threads 8
```

By default `annotate` uses every annotation database (`kofam`, `eggnog`, `deepkoala`, `dbcan`) already downloaded in `--database-dir`, and prints the list it picked. Pass `--databases` to run only some of them, e.g. `--databases kofam eggnog`.

For eggNOG, both `eggnog.db` and `eggnog.taxa.db` must be nonempty, along with the search index for the selected mode. Run `kolach check` to see which modes are available. Snakemake tracks these files directly, so an updated index can trigger reannotation even when the download marker stays unchanged.

To start from a nucleotide genome FASTA instead of predicted proteins, pass `-g/--genome-fasta` in place of `-p/--protein-fasta`. `kolach` runs `pyrodigal` (default: `-O/--prodigal-mode meta`, metagenomic mode) to write `genes/proteins.faa`, `genes/genes.fna`, and `genes/genes.gff` (or `genes/<genome>.{faa,fna,gff}` for several genomes), then annotates the predicted proteins. Gene prediction can be tuned with `-O/--prodigal-mode {meta,single}`, `-J/--translation-table` (`auto` in `meta` mode, or a valid Prodigal genetic code integer such as `11`, `4`, `25`), and `-w/--closed-ends` (disallow genes running off contig edges); these options are rejected for protein inputs. Translation omits terminal `*` characters because DeepKOALA reads them as unknown residues.

### Several genomes in one run

`-p/--protein-fasta` and `-g/--genome-fasta` accept several FASTAs, or directories of them (files ending in `.faa`, `.fa`, `.fasta`, `.fna` and the other usual FASTA suffixes, optionally `.gz`; subdirectories are not searched):

```bash
kolach annotate --genome-fasta bins/ --database-dir /path/to/databases --output-dir kolach_output --add-specialisations
```

Alternatively, pass `-Z/--genome-sheet` (mutually exclusive with `-p`/`-g`) pointing to a minimal TSV with a `genome` column plus either `genome_fasta` or `protein_fasta` (not both). Relative FASTA paths are resolved against the sheet's parent directory. This works for both single-row and multi-row sheets and lets you assign explicit genome names without renaming FASTA files. Genome names must be unique and must not be `-` (the tables' missing-value marker), and each FASTA may appear only once.

When using `-p`/`-g`, each FASTA is one genome named after its file without the FASTA suffix (`bins/mag_01.fna.gz` → `mag_01`). Genome names must be unique, must not start with `.`, and must not contain whitespace, braces or quotes; hidden files in a directory are skipped.

Each genome is annotated on its own, by the same steps and settings as `kolach annotate` on that FASTA alone: gene prediction, every annotation tool, integration, pathways and specialisation (the genome ID is the genome's name). A genome's results therefore do not depend on which other genomes are in the run, including KOfam E-values, which depend on the number of proteins searched. Under `--executor slurm`, every step of every genome is its own job, so genomes run in parallel. Each genome repeats each tool's start-up (loading the KOfam profiles, the eggNOG and DeepKOALA databases), which is the cost of keeping genomes independent.

When every genome has finished, `kolach` writes combined tables under `annotations/` and `metabolism/`:

- `annotations/kolach_annotations.tsv` and `annotations/kolach_evidence.tsv`: every genome's rows, in input order, with gene IDs `<genome>__<gene>` alongside embedded `genome` and `source_gene_id` columns (`kolach compare`, `kolach specialise` and `kolach report` read genomes from that column). All other values are copied unchanged.
- `annotations/kolach_genome_summary.tsv`: one per-genome QC summary row (`genome`, `total_genes`, `annotated_genes`, `annotated_pct`, counts per `consensus_level`, `dbcan_genes` when dbCAN ran, `called_kegg_modules`/`called_emerge_pathways`/`called_cazy_substrates` when `--add-specialisations` ran, plus any columns joined from `-z/--metadata`).
- With `--add-specialisations`: `metabolism/kolach_specialisations.tsv`, `metabolism/kolach_metabolic_pathways.tsv`, `metabolism/kolach_kegg_modules.tsv`, `metabolism/kolach_product_refined.tsv`, `metabolism/kolach_specialisation_assessment.tsv`, `metabolism/kolach_cazy_substrates.tsv`, `metabolism/kolach_graftm_markers.tsv`, `metabolism/kolach_specialisation_metadata.json` (and `metabolism/kolach_kegg_module_matrix.tsv` with `--write-matrices`). Per-genome intermediates under `.per_genome/<genome>/` are removed automatically once combined.

Each input FASTA is one genome; a FASTA holding several genomes is not supported (split it into one FASTA per genome). `--genome-id` is for a single input FASTA and is rejected with several. A single FASTA, given directly, as the only FASTA in a directory, or as a single-row `--genome-sheet`, uses the same step-first layout directly under `--output-dir`.

### Output layout

| Location | Files |
| :--- | :--- |
| `<output-dir>/` | `kolach_run.json` (run manifest). |
| `annotations/` | Gene-level consensus and per-genome QC: `kolach_annotations.tsv`, `kolach_evidence.tsv` (with embedded `genome` and `source_gene_id` columns for multi-genome runs), and `kolach_genome_summary.tsv`. |
| `metabolism/` | Genome-level calls (with `--add-specialisations`): `kolach_specialisations.tsv`, `kolach_metabolic_pathways.tsv`, `kolach_kegg_modules.tsv`, `kolach_cazy_substrates.tsv`, `kolach_product_refined.tsv`, `kolach_specialisation_assessment.tsv`, `kolach_graftm_markers.tsv`, `kolach_specialisation_metadata.json`, and optional `kolach_kegg_module_matrix.tsv`. |
| `visualizations/` | Interactive HTML reports: `kolach_pathways.html` (`--add-report` / `kolach report`) and `kolach_genome_plot.html` (`--add-genome-plot` / `kolach plot-genome`). |
| `genes/` | Predicted genes from `--genome-fasta` (or a `genome_fasta` `--genome-sheet`): `proteins.faa`, `genes.fna`, `genes.gff` (single genome) or `<genome>.{faa,fna,gff}` (multi-genome). |
| `tools/` | Optional per-tool intermediates (kept only with `-K/--keep-tool-outputs`, or `tools/dbcan/` with `-k/--dbcan-keep-raw`): `kofam/`, `eggnog/`, `deepkoala/`, `dbcan/`, `graftm/`. |

Use a fresh output directory when rerunning an older run.

### Run manifest

When the workflow succeeds, `annotate` writes `kolach_run.json` to `--output-dir`. It records the kolach version, the command line and workflow settings, the path and SHA-256 of each input FASTA, the databases used (each download manifest; KOfam `ko_list` SHA-256; the eggNOG database version; the DeepKOALA release and model; the dbCAN, GraftM, KEGG module and KEGG map caches when used), the versions of the packages and executables the run called, and the SHA-256 of each main output. Large database files (KOfam profiles, eggNOG and DIAMOND databases) are recorded by size and modification time rather than hashed. The manifest is deleted when a run starts and rewritten only on success, so if it is present, it describes the outputs next to it.

A gzipped protein FASTA is decompressed to a temporary `.input_proteins.faa` under `genes/` (`.<genome>.input.faa` with several genomes), which the tools read and which is deleted when they finish.

### Key options

- `-p/--protein-fasta`, `-g/--genome-fasta`, or `-Z/--genome-sheet`: Select protein FASTAs, nucleotide genome FASTAs (files or directories), or a minimal genome-sheet TSV (`genome` + `genome_fasta` or `protein_fasta`). Genome inputs run through `pyrodigal` before annotation.
- `-O/--prodigal-mode`: Pyrodigal gene prediction mode (`meta` [default] or `single`).
- `-J/--translation-table`: Genetic code for pyrodigal (`auto` [default in `meta` mode] or a valid Prodigal genetic code integer such as `11`, `4`, `25`).
- `-w/--closed-ends`: Disallow predicted genes running off contig edges.
- `-C/--prodigal-chunksize`: Deprecated `pprodigal` option retained for compatibility; `pyrodigal` schedules contigs directly.
- `-d/--databases`: Annotation databases to run (default: all of `kofam`, `eggnog`, `deepkoala` and `dbcan` found in `--database-dir`).
- `-m/--deepkoala-model`: `full` (complete proteins, default) or `frag` (metagenomic fragments).
- `-v/--device`: Compute device for DeepKOALA (`auto`, `cpu`, or `cuda`).
- `-b/--batch-size`: Batch size for DeepKOALA inference (default: `64`).
- `-M/--eggnog-mode`: Search mode (`diamond` [default] or `mmseqs`; `mmseqs` requires `kolach download --databases eggnog --eggnog-mmseqs`).
- `-s/--eggnog-sensmode`: DIAMOND sensitivity mode (default: upstream sensitive iterative search).
- `-n/--eggnog-min-bitscore` / `-E/--eggnog-max-evalue`: eggNOG retention thresholds (default: `60.0` / `1e-5`).
- `-u/--eggnog-filter-multi`: Resolve multi-KO orthology groups (`disambiguate` [default] or `none`).
- `-c/--conflict-strategy`: Adjudication for disjoint tool calls (`multiple` [default] or `priority`).
- `-H/--skip-bitscore-heuristic`: Disable the KOfam sub-threshold rescue heuristic.
- `-f/--heuristic-bitscore-fraction`: Fraction of the KOfam profile threshold used to rescue below-threshold hits (default: `0.75`).
- `-e/--heuristic-e-value`: Maximum E-value for KOfam hit rescue consideration (default: `1e-5`).
- `-z/--metadata`: Optional per-genome metadata TSV (e.g. CheckM2 completeness/contamination, GTDB taxonomy; genome ID column is `genome` if present, else the first column). Attached to `annotations/kolach_genome_summary.tsv`, specialisation tables (`--add-specialisations`), and HTML reports (`--add-report`, `--add-genome-plot`).
- `-R/--add-report`: Write `visualizations/kolach_pathways.html`, the interactive KEGG map viewer (see [Browsing KEGG Pathway Maps](#7-browsing-kegg-pathway-maps)); with several genomes, one viewer covers them all.
- `-L/--add-genome-plot`: Write `visualizations/kolach_genome_plot.html` (requires nucleotide genome inputs; for protein inputs, run `kolach plot-genome -a <output-dir> -F <genes.gff> [-c <contigs.fna>]` after `annotate`).
- `-K/--keep-tool-outputs`: Retain per-tool intermediate tables under `tools/` (otherwise deleted after integration and specialisation).
- `-N/--dry-run`: Preview the annotation plan without running tools or modifying `kolach_run.json`.

---

## 3. Standalone Table Integration

Pre-computed annotation tables can be integrated directly:

```bash
kolach integrate \
    --protein-fasta proteins.faa \
    --kofam-table kolach_output/tools/kofam/annotations.tsv \
    --deepkoala-table kolach_output/tools/deepkoala/annotations.tsv \
    --eggnog-table kolach_output/tools/eggnog/annotations.tsv \
    --output-file kolach_annotations.tsv \
    --evidence-file kolach_evidence.tsv \
    --database-dir /path/to/databases
```

When `--protein-fasta` is given, gene IDs (the first token of each header) must be unique; duplicates are rejected. See [Consensus & Integration](consensus.md) for the reconciliation rules and [Output Schemas](schemas.md) for column definitions.

---

## 4. Running on Slurm

`annotate` and `download` can run as one small controller job that submits heavy steps as separate Slurm jobs. These include `predict_genes` (when `--genome-fasta` or a `genome_fasta` `--genome-sheet` is used), `kofam`, `eggnog`, `deepkoala`, `dbcan`, `graftm`, and the associated database downloads. Light steps (`integrate_annotations`, `annotate_pathways`, `specialise_genomes`, `combine_genomes`, `summarize_genomes`, `build_report`, `build_genome_plot`, and the KEGG hierarchy/module/map downloads) are `localrules` and run inside the controller.

```bash
#!/bin/bash
#SBATCH --job-name=kolach
#SBATCH --account=PDS0325
#SBATCH --cpus-per-task=2
#SBATCH --time=24:00:00

source /path/to/miniforge3/bin/activate kolach
# exec: kolach must be the job's main process to cancel its jobs if this job is cancelled.
exec kolach annotate \
    --protein-fasta proteins.faa \
    --database-dir /path/to/databases \
    --databases kofam eggnog deepkoala \
    --output-dir kolach_output \
    --threads 2 \
    --executor slurm --slurm-account PDS0325
```

Slurm options (for both `annotate` and `download`):

- `--executor`: `local` (default) or `slurm`.
- `--slurm-account`: Account charged for the submitted jobs (required with `--executor slurm`).
- `--slurm-partition`: Partition for the submitted jobs (default: the cluster default).
- `--jobs`: Maximum number of Slurm jobs queued or running at once (default: `10`).
- `--slurm-profile`: A Snakemake profile directory that replaces the bundled per-step resources.
- `--slurm-gpu-partition` (`annotate` only): Partition for the DeepKOALA job. A GPU is requested only with `--device cuda`.

With `--executor slurm`, `--threads` sets the controller's CPUs for the light steps. Each tool's CPUs, memory and walltime come from the bundled profile `src/kolach/workflows/profiles/slurm/config.yaml`; for example, `predict_genes` (`pyrodigal`) gets 8 CPUs, 32 GB and 2 h (assemblies up to ~2.7 Gbp), eggNOG gets 16 CPUs, 64 GB and 12 h, and KOfam gets 8 CPUs, 32 GB and 6 h. To change them, copy that file into a directory, edit it, and pass the directory with `--slurm-profile`. A custom profile should give every tool `set-threads` and `mem_mb`: a missing tool gets `--threads` CPUs and Snakemake's small default memory. The profile's `default-resources` are kept, and `--slurm-account` / `--slurm-partition` take precedence over it. `slurm_extra` may not set options the executor manages itself (such as `--qos`, `--mem`, `--time` or `--comment`); kolach rejects those before submitting.

Controller sizing for large multi-genome runs: because `combine_genomes`, `summarize_genomes`, `build_report`, and `build_genome_plot` run as `localrules` inside the controller, allocate enough controller memory and CPUs when annotating dozens or hundreds of genomes (e.g., 4 CPUs / 16–32 GB RAM for 50–200 genomes, especially with `--add-report`).

Notes:

- Run from a directory on a shared filesystem. Snakemake keeps its state in `.snakemake/` there, and job logs go to `.snakemake/slurm_logs/`.
- Each run writes its config to a uniquely named file in `<output-dir>/.kolach/` (or `<database-dir>/.kolach/` for downloads), where the submitted jobs read it. The file is removed when the run ends.
- Submitted jobs inherit the controller's environment, so activate the kolach environment before calling kolach.
- When the controller itself runs as a Slurm job, the plugin warns `You are running snakemake in a SLURM job context. This is not recommended`. This setup works, and it keeps the controller off the login node. The alternative is to run the same command on a login node inside `tmux`/`screen`.
- Give the controller enough walltime for the whole run. If the controller job is cancelled or reaches its walltime, kolach cancels the jobs it submitted. This only works when the batch script starts kolach with `exec`, as in the example: without it, Slurm kills kolach together with the batch shell, and the submitted jobs keep running until you `scancel` them.
- Slurm usually stops the controller before Snakemake removes its lock, so the re-run fails with `LockException`. First check that no controller is still running for that directory (`squeue -u $USER`), and `scancel` any leftover kolach jobs. Then remove the stale lock with `rm -r .snakemake/locks` in the run directory and re-run; it resumes from finished outputs.
- The Slurm executor needs `snakemake-executor-plugin-slurm`, which is included in `environment.yaml` and `pixi.toml`.

---

## 5. Re-evaluating Specialisations (`kolach specialise`)

`kolach specialise` re-evaluates EMERGE pathways, KEGG modules, CAZy substrates, and AnnoGuild guilds from a finished `kolach annotate` output directory without re-running KOfam, eggNOG, DeepKOALA, dbCAN, or GraftM. Use it to test alternate coverage thresholds, custom reaction/pathway rules, KEGG signature modules, or to join updated metadata:

```bash
kolach specialise \
    --annotation-dir kolach_output \
    --output-dir kolach_specialise_relaxed \
    --reaction-threshold 0.6 \
    --ko-threshold 0.5 \
    --include-signature \
    --write-matrices \
    --metadata genome_metadata.tsv
```

Key options:

- `-a/--annotation-dir`: Finished `annotate` output directory (reads `annotations/kolach_annotations.tsv` and, when present, `metabolism/kolach_graftm_markers.tsv`).
- `-o/--output-dir`: Destination directory (must differ from `--annotation-dir` so original reports remain intact).
- `-r/--reaction-threshold` / `-k/--ko-threshold`: Minimum fraction of a route's reactions present (default `0.7`) and minimum KO coverage (default `0.6`).
- `-R/--reactions-file` / `-P/--pathways-file`: Custom reaction and EMERGE pathway TSVs.
- `-D/--database-dir`: Directory containing `kegg_modules.json`. The run's recorded cache takes precedence over `KOLACH_DB` when this option is omitted.
- `-U/--include-signature` / `-W/--write-matrices`: Include KEGG signature modules / write the wide `kolach_kegg_module_matrix.tsv`.
- `-i/--genome-id`: Override the genome name for single-FASTA runs.
- `-m/--metadata`: Optional per-genome metadata TSV joined into the specialisation tables.

See [Metabolic Specialisation](specialisation.md) for the full rule set, GraftM marker refinement, and output tables.

---

## 6. Comparing Groups of Genomes

`kolach compare` tests which features are present more often in some groups of genomes than in others. It is a Python port of anvi'o's [`anvi-compute-functional-enrichment-across-genomes`](https://anvio.org/help/main/programs/anvi-compute-functional-enrichment-across-genomes/) and uses the same statistics. If you use it, please cite Shaiber, Willis et al. (2020), *Genome Biology* 21:292, [doi:10.1186/s13059-020-02195-w](https://doi.org/10.1186/s13059-020-02195-w).

```bash
kolach compare \
    --annotation-dir kolach_output \
    --groups groups.tsv \
    --features ko pathway cazy cazy-substrate specialisation module \
    --database-dir /path/to/databases \
    --output-dir kolach_compare
```

When you reuse an output directory, `compare` checks automatically discovered metabolism tables against the current run settings and available checksums. A mismatch stops the comparison. Explicit table flags override discovery for those tables. Older directories without provenance remain readable, so check their inputs before comparing groups.

Inputs:

- `-d/--annotation-dir` (or explicit `-a/--annotation-table`, `-m/--metabolic-pathways-table`, `-M/--modules-table`, `-C/--cazy-substrates-table`): pointing `-d/--annotation-dir` at a `kolach annotate` output directory auto-discovers `annotations/kolach_annotations.tsv`, `metabolism/kolach_metabolic_pathways.tsv`, `metabolism/kolach_kegg_modules.tsv`, and `metabolism/kolach_cazy_substrates.tsv` (explicit table flags override).
- `-c/--genome-column` (a column of the annotation table; default `genome`, which a multi-genome `annotate` run embeds automatically) assigns genes to genomes.
- Group definitions — supply either `-g/--groups` OR `-z/--metadata` with `-l/--group-column` (not both):
  - `-g/--groups`: an anvi'o groups-txt TSV with a header row, genome names in the first column (`item` or `genome`), and a `group` column.
  - `-z/--metadata` + `-l/--group-column`: read genome group labels directly from a named column of a per-genome metadata TSV.
  - At least two groups are required. Genomes without a group are not compared, but, as in anvi'o, a feature found only in them is still reported with no presence in any group (score 0, p-value 1), and it counts towards the q-values. With `-u/--include-ungrouped`, those genomes are compared as an extra group named `UNGROUPED`. This option is kolach's own: anvi'o's `--include-ungrouped` has no effect in its across-genomes program.
- `-f/--features` (default `ko`):
  - `ko`: KOs in `-k/--ko-column` (default `accepted_ko`).
  - `pathway`: KEGG pathway maps (`[PATH:...]` entries of `ko00001.json`; BRITE groups are not counted). A genome has a pathway if at least one of its KOs is in it, so this shows which pathways a group has any genes for, not which ones are complete. Needs `-D/--database-dir`; `ko00001.json` is downloaded there if missing.
  - `cazy`: dbCAN HMM families and subfamilies in `dbcan_id` (needs an annotation run with dbCAN).
  - `cazy-substrate`: CAZy substrates with `called = True` in `metabolism/kolach_cazy_substrates.tsv` (auto-discovered via `-d/--annotation-dir` or passed via `-C/--cazy-substrates-table`).
  - `specialisation`: pathways with `called = True` in `metabolism/kolach_metabolic_pathways.tsv` from `annotate --add-specialisations` or `specialise`.
  - `module`: KEGG modules with `called = True` in `metabolism/kolach_kegg_modules.tsv` (`-M/--modules-table`). Supply one explicit call per module for every annotation genome, with the same module inventory across genomes.
- `-q/--qlambda`: maximum lambda for q-value estimation, in `[0.05, 1)` (see below).

For each feature type, kolach writes to `--output-dir`:

- `kolach_compare_<feature>_occurrence.tsv`: `feature`, `description`, `associated_groups`, then `p_<group>` (fraction of the group's genomes that have the feature) and `N_<group>` (number of genomes in the group) for each group.
- `kolach_compare_<feature>_enrichment.tsv`: the same rows with `enrichment_score`, `unadjusted_p_value` and `adjusted_q_value`, sorted by `enrichment_score` (highest first).
- `kolach_compare_metadata.json`: groups, excluded genomes, input checksums, and the q-value settings used for each feature type.

Features are identified by their ID (KO, pathway map, CAZy family). anvi'o's across-genomes program groups functions by their name instead, so KOs that share a definition become one row there.

Statistics (as in anvi'o's `anvi-script-enrichment-stats`):

- Each feature is tested with the Rao score test of a binomial GLM (`present ~ group`). With a single group factor, the statistic equals Pearson's chi-square for the group × present/absent table, with `(number of groups − 1)` degrees of freedom. A feature that is in all genomes, or in none, gets score `0` and p-value `1`.
- p-values are converted to Storey q-values (R `qvalue`, smoother estimate of pi0 with 3 degrees of freedom), separately for each feature type. The lambdas run from `0.05` to `--qlambda` (default: the smaller of `0.95` and the largest p-value) in steps of `0.05`. If pi0 cannot be estimated, lambda `0.2` alone is tried; if that also fails, q-values are `NA`. If the largest p-value is below `0.05`, the command stops and asks for `--qlambda`.
- `associated_groups` lists the groups in which the feature's frequency is higher than across all compared genomes (anvi'o's `get_enriched_groups`; `-` if none). anvi'o's across-genomes program instead lists every group in which the feature occurs.
- kolach computes the score statistic exactly. R's `glm` stops iterating at a tolerance of `1e-8`, so anvi'o's scores can differ from kolach's by a few `1e-4` (relative), and very small p-values by up to about `1e-2` (relative). With a tighter tolerance, R gives kolach's values. Rows with equal scores are ordered by feature ID. `tests/compare_validation/` compares the two implementations.

---

## 7. Browsing KEGG Pathway Maps

`kolach report` writes `kolach_pathways.html`, a single self-contained page (no internet needed to open it) for browsing every KEGG reference map with a run's calls. Add `--add-report` to `annotate` to write it at the end of the run, or build it from a finished output directory:

```bash
kolach report --annotation-dir kolach_output --database-dir /path/to/databases
```

- **Index:** four tabs. *KEGG maps* lists every map with the number of KO boxes that are accepted, alternative-only and not called, coverage, and (with `--add-specialisations`) how many of the map's KEGG modules are complete. *KEGG modules* lists every module with its completeness call, reaction, KO and strict step coverage, and accepted KOs. *EMERGE pathways* lists the 55 pathways that `--add-specialisations` scores (nitrogen, sulfur, carbon and phosphorus redox, fermentations, sugar degradation, methanogenesis, carbon fixation and others) with each genome's call, coverages and signature, above the genome's specialisation, nitrogen and sulfur labels. *dbCAN CAZymes* (runs annotated with dbCAN) lists the CAZy substrates (whether any gene carries a family;EC pair of the substrate's DRAM2 rules, as `--add-specialisations` calls them; polymer substrates count toward the generalist and macromolecule-degrader labels) and, under a second switch, every CAZyme family with its gene count, class and dbCAN-sub substrates. Search by map, module or pathway name or ID, KO, gene symbol, EC number, gene ID or compound; filter by class or coverage; sort any column.
- **Map:** KO boxes (reaction lines on global and overview maps) are green when some gene's `accepted_ko` is one of the box's KOs, orange when one is only in `alternative_kos`, and grey otherwise. A dashed outline marks a box with only below-threshold tool hits. Two layouts:
  - *Untangled* (default for standard maps) redraws the map as a layered graph without crossing clutter. Metabolic maps become compounds joined by their reactions, with the KO boxes that catalyse the same reaction stacked together; compounds used by many reactions are repeated, as on KEGG's own maps. Maps without reactions (signalling, two-component systems) use KEGG's relations: arrows activate or express, bars inhibit, dashed lines are indirect, and `+p` and similar mark modifications; complexes are drawn as groups. Each connected part is laid out on its own and packed into a block; entries with no connection and the linked maps are listed below.
  - *KEGG positions* keeps KEGG's coordinates. Compound names are placed where they overlap the fewest boxes.

  Every label is written in full: untangled boxes grow and wrap to fit their names, and fixed-size KEGG boxes shrink the font and wrap (a box that stands for several KOs shows the first name and `+N`). Pan and zoom, label boxes by EC, KO or gene symbol, and click a map link to open that map.
- **Module diagram:** each KEGG module can be opened on its own (from the module index, a map's Modules tab, or `#module=M00001`). Its steps are drawn in order, joined by the compounds KEGG lists for their reactions. Inside a step, alternatives are stacked and complex subunits sit side by side, each KO coloured like the map boxes; optional subunits are dashed. Each step shows whether accepted KOs satisfy it, and the side panel gives kolach's completeness call, coverages against the thresholds, and the maps that contain the module. Clicking a KO shows its genes and evidence.
- **EMERGE pathway diagram:** each pathway opens on its own (`#sp=nitrogen_redox-denitrification`). Its numbered reactions are joined along the pathway's routes (a long single route wraps into rows); inside a reaction, alternative enzymes are stacked and required subunits sit side by side. A KO or marker is green when the pathway was scored with it, orange when it is only an alternative call, and dashed when the genome has a call that was not counted (an ambiguous KO that GraftM did not refine to this marker, or one a GraftM placement excluded). Reactions with any feature are ticked, the reported route is outlined, and the side panel gives the call, reaction and KO coverage against the thresholds, the signature, every route's coverages, and the missing features. Clicking a marker such as narG (K003700) shows the GraftM placements of the genome's K00370 genes. When the run has no specialisation step, the report scores the pathways from the accepted KOs alone (no GraftM refinements) and says so. A run table made by an earlier kolach version whose calls these rules no longer reproduce is flagged; its calls are shown as written.
- **CAZy substrate and family views:** a substrate (`#cz=CAZy-Cellulose`) shows each of its DRAM2 rules as a block of family;EC pairs: green when a gene carries the pair, dashed when the family is present only with another EC. A family (`#fam=GH13`) is drawn left to right from the family through the ECs it is paired with to the substrates whose rules use each pair. Clicking a pair lists the genes behind it with their dbCAN families, methods (HMMER, DIAMOND, dbCAN-sub), family;EC pairs, dbCAN-sub substrate and accepted KO. Substrates are called by the report with kolach's rules, so runs without `--add-specialisations` get them too; if the run's `kolach_cazy_substrates.tsv` disagrees (older rules), the page says so. KO gene cards elsewhere link to the gene's dbCAN families.
- **Details:** clicking a box lists its KOs and, for each, the genes behind the call with their consensus level and every tool hit (bit score or DeepKOALA probability against its cut-off, E-value, and status). The Modules tab shows each linked module's reaction and KO coverage against the completeness thresholds, strict step completeness, the module definition with present KOs coloured, and outlines the module's KOs on the map.
- **Several genomes, metadata, and enrichment overlays:** a multi-genome run's report has a genome selector, cross-genome comparison/matrix views, consensus/tool-agreement diagnostics, and each box's details show the KO's status in the other genomes. `-g/--genomes` limits the report to a subset of genomes, `-M/--metadata` displays per-genome metadata columns, and `-C/--compare-dir` overlays `kolach compare` enrichment results onto KEGG maps. Standalone reports reuse genome assignments saved by `annotate` (the recorded genome name, or a multi-genome run's embedded `genome` column). Use `--genome-id` to rename a single-genome run.
- The URL keeps the view (`#map=ko00010&g=bin1&entry=18`, `#module=M00009&ko=K01647`, `#sp=Calvin_Benson-all&ko=K01601`, `#cz=CAZy-Cellulose&pair=GH8;EC:3.2.1.4`, `#fam=GH13`, `&layout=kegg`, `&labels=ko`), so a link opens the same view. `&bare=1` shows only the drawing, for figures.

The map cache holds geometry, KEGG relations and module reaction/compound lists only; no KEGG map images are downloaded. The page includes [dagre](https://github.com/dagrejs/dagre) 0.8.5 (MIT) for the layered layouts (`src/kolach/report/data/THIRD_PARTY_LICENSES.txt`). Box colours follow the rule KEGG Mapper and anvi'o's `anvi-draw-kegg-pathways` use (a box is coloured when any of its KOs is present). `tests/pathway_viewer_validation/` checks every box of every map against anvi'o's drawings of the same calls.

---

## 8. Circular Genome Plot

`kolach plot-genome` draws each genome as a circle of its contigs and labels the general functions encoded on them: the genes of called EMERGE pathways, grouped into eight categories (nitrogen cycling, sulfur cycling, carbon fixation, methane metabolism, fermentation and acetogenesis, sugar degradation, polysaccharide degradation from called CAZy substrates, and other functions such as chemotaxis, flagella and phosphorus redox). It writes `kolach_genome_plot.html`, a self-contained page with a genome selector and SVG/PNG download for figures.

```bash
# Runs started from genomes (--genome-fasta) already have gene positions:
kolach plot-genome --annotation-dir kolach_output --database-dir /path/to/databases
# Runs started from proteins need the genes' GFF (and, for exact lengths and GC, the contigs):
kolach plot-genome -a kolach_output -D /path/to/databases --gff genes.gff --contigs scaffolds.fna
```

- **Rings, outside in:** contigs (largest first, with a scale and names on large contigs), one lane per function category with a mark for each gene, gene density, and GC content against the genome mean (with `--contigs`).
- **Labels:** each label is a cluster of neighbouring genes of one category, naming its pathways, gene symbols and position (`Nitrate reduction · narG narH · contig 0 618 kb`). Each category's cluster gap widens, most crowded category first, until the chosen number of labels (16 to 60, default 24) remains; in fragmented assemblies a cluster can span neighbouring contigs. Labels are never cut short.
- **Interaction:** hover for a gene or cluster summary; click for its genes, KOs, dbCAN families and pathways (which open the pathway or substrate views). Switches show all EMERGE pathways with features instead of called ones, and hide CAZy substrates. The side panel lists every category's gene and cluster counts and every plotted gene.
- `--gff` takes one or more GFF3 files (Prodigal's, or another caller's such as DRAM's `genes.gff`); genes are matched by their `ID` attribute or Prodigal's `<contig>_<n>` names, with or without a multi-genome run's `<genome>__` prefix. `--contigs` takes contig FASTA files. `--database-dir` is optional and only adds gene symbols. `-M/--metadata` attaches per-genome metadata to the plot. `--genomes` and `--genome-id` work as for `kolach report`.
- When genomes share gene or contig IDs, name each genome's GFF and FASTA after that genome or put them in a genome-named folder. Give a pooled file a distinct name and use IDs that identify its genomes unambiguously.

---

## 9. Exporting Annotations (`kolach export`)

`kolach export` converts Kolach consensus annotations into standard bioinformatics formats:

```bash
kolach export \
    --annotation-dir kolach_output \
    --output-dir exports \
    --formats kegg-mapper anvio fasta gff3 genbank
```

Supported `-f/--formats` (default `kegg-mapper`):

- `kegg-mapper`: Two-column `gene_id<TAB>KO` TSV (no header) ready for KEGG Mapper / Reconstruct.
- `anvio`: Five-column `functions-txt` TSV for `anvi-import-functions`. Integer gene IDs from the target contigs database are used directly; for other IDs, pass `-I/--anvio-gene-map` with a TSV mapping full Kolach `gene_id` (including `<genome>__` prefix when present) to integer `gene_callers_id`.
- `fasta`: Annotated protein FASTA with KO, definition, and dbCAN annotations appended to sequence headers (auto-discovers `genes/` proteins from `--annotation-dir`, or supply `-p/--protein-fasta`).
- `gff3`: GFF3 with `ko`, `product`, `consensus_level`, and `dbcan` attributes (auto-discovers `genes/` GFFs from `--annotation-dir`, or supply `-F/--gff`).
- `genbank`: Per-genome GenBank (`.gbk`) flatfiles combining contigs (`-c/--contigs`), GFF CDS coordinates (`-F/--gff`), protein translations (`-p/--protein-fasta`), and functional qualifiers.

Additional options: `-t/--annotation-table` (override `--annotation-dir` discovery), `-A/--include-alternatives` (include `alternative_kos` alongside `accepted_ko` where supported), and `-g/--genomes` (export only selected genomes).
