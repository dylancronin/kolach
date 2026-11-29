# kolach

Genome annotation targeting KEGG Orthologies (KOs).

Optional CAZyme annotation is available with `--databases dbcan` for both
`download` and `annotate` (`annotate` runs it by default once it is downloaded). It runs dbCAN family/subfamily HMM searches and CAZy
DIAMOND searches, appends supplementary columns to the gene table, and retains
domain-level evidence in `kolach_evidence.tsv`, with an overview-style summary
in `dbcan_overview.tsv`. Raw files are optional (`--dbcan-keep-raw`).
See [dbCAN usage and validation](docs/dbcan.md).

Genome-level metabolic specialisation is available with
`kolach annotate --add-specialisations`. It evaluates AnnoGuild's EMERGE pathway
rules and guild priorities on Kolach's KOs, refines shared KOs (pmoA/amoA,
dsrA/rdsrA, ...) with lineage-aware GraftM placement, and calls CAZy substrates
from dbCAN using DRAM2's current rules. It also reports KEGG module completeness
from the module cache fetched by `kolach download`. Download `dbcan` and `graftm`
databases first. See the [walkthrough](docs/specialisation.md) and
[update history](CHANGELOG.md).

`kolach` provides unified workflows to download databases and assign KO identifiers to protein sequences using three complementary methods:
- **KOfam**: Profile HMM searches with bitscore thresholds and heuristic rescue. The search runs HMMER 3.4 through pyhmmer, which shares the profiles across `--threads` cores (results match `hmmsearch --tblout` exactly; see `tests/kofam_pyhmmer_benchmark/`).
- **DeepKOALA**: Deep learning GRU models for complete or fragmented sequences.
- **eggNOG**: Orthology assignment via eggNOG orthologous groups and DIAMOND/MMseqs2.

---

## Installation

```bash
conda env create -f environment.yaml
conda activate kolach
```

The environment includes dbCAN 5.2.9, GraftM 0.15.1 with its placement tools
(pplacer, guppy, mafft, FastTree), and the external search tools. GraftM is
installed with pip because its bioconda recipe pins HMMER 3.2.1; the
environment keeps HMMER 3.4. To update an existing environment from this
checkout:

```bash
conda env update -n kolach -f environment.yaml
conda activate kolach
python -m pip install -e .
```

Installing with `python -m pip install .` (or `python -m pip install -e .` for
development) also installs dbCAN 5.2.9 and its Python dependencies. Pip does not
install Snakemake, HMMER, DIAMOND, MMseqs2, eggNOG-mapper, DeepKOALA, pplacer,
guppy, mafft or FastTree; use `environment.yaml` for the complete tool
environment. Optional Python extras: `python -m pip install "kolach[deepkoala]"`
(PyTorch) and `"kolach[graftm]"` (GraftM, for `--add-specialisations`).
Download annotation databases separately with `kolach download`; specialisation
needs `--databases dbcan graftm`.

Check a new environment:

```bash
kolach --version
graftM --version          # GraftM v0.15.1
hmmsearch -h | head -2    # HMMER 3.4
run_dbcan version         # dbCAN version: 5.2.9
```

---

## Usage

### 1. Download Databases

```bash
kolach download --database-dir /path/to/databases --databases kofam deepkoala eggnog
```

Optional download flags:
- `--deepkoala-release`: Model release tag (`latest` or release tag like `202608`, default: `latest`). `latest` is resolved against GenomeNet on every run, so re-running the download picks up newly published models.
- `--refresh-kegg`: re-download the KEGG Orthology hierarchy and module cache even if present. With no `--databases`, only these two files are fetched. A failed refresh keeps the existing files. Use it also to repair an empty or corrupt `ko00001.json`, which an ordinary download treats as present.

The KEGG Orthology hierarchy (`ko00001.json`) used by `--add-pathways` and the KEGG module cache (`kegg_modules.json`) used by `--add-specialisations` are downloaded alongside the selected databases when missing, so annotation runs do not need network access. Existing copies are reused; refresh them with:

```bash
kolach download --database-dir /path/to/databases --refresh-kegg
```

### 2. Annotate Proteins or Genomes

```bash
kolach annotate \
    --protein-fasta proteins.faa \
    --database-dir /path/to/databases \
    --output-dir kolach_output \
    --threads 8
```

By default `annotate` uses every annotation database (kofam, eggnog, deepkoala, dbcan) already downloaded in `--database-dir`, and prints the list it picked. Pass `--databases` to run only some of them, e.g. `--databases kofam eggnog`.

To start from a nucleotide genome FASTA instead of predicted proteins, pass `--genome-fasta` in place of `--protein-fasta`. `kolach` will first run `pprodigal` (`prodigal -p meta`) in parallel to write `prodigal_proteins.faa`, `prodigal_genes.fna`, and `prodigal_genes.gff` in `--output-dir`, then annotate the predicted proteins. The terminal `*` stop codon is removed from `prodigal_proteins.faa`, so the proteins match stop-free inputs (DeepKOALA would otherwise read `*` as an unknown residue). A `--gene-genome-map` must use the predicted gene IDs (`<contig>_<n>`); it is checked as soon as gene prediction finishes.

#### Several genomes in one run

`--protein-fasta` and `--genome-fasta` accept several FASTAs, or directories of them (files ending in `.faa`, `.fa`, `.fasta`, `.fna` and the other usual FASTA suffixes, optionally `.gz`; subdirectories are not searched):

```bash
kolach annotate --genome-fasta bins/ --database-dir /path/to/databases --output-dir kolach_output --add-specialisations
```

Each FASTA is one genome, named after its file without the FASTA suffix (`bins/mag_01.fna.gz` → `mag_01`). Names must be unique, must not start with `.`, and must not contain whitespace, braces or quotes; hidden files in a directory are skipped.

Each genome is annotated on its own, in `genomes/<genome>/`, by the same steps and settings as `kolach annotate` on that FASTA alone: gene prediction, every annotation tool, integration, pathways and specialisation (the genome ID is the genome's name). A genome's results therefore do not depend on which other genomes are in the run: its files in `genomes/<genome>/` are the same as a run on that FASTA alone would write, including KOfam E-values, which depend on the number of proteins searched. Under `--executor slurm`, every step of every genome is its own job, so genomes run in parallel. Each genome repeats each tool's start-up (loading the KOfam profiles, the eggNOG and DeepKOALA databases), which is the cost of keeping genomes independent.

When every genome has finished, `kolach` writes combined tables to `--output-dir`:
- `kolach_annotations.tsv` and `kolach_evidence.tsv`: every genome's rows, in input order, with gene IDs `<genome>__<gene>` so they are unique across genomes. All other values are copied unchanged.
- `kolach_gene_genome_map.tsv` (`gene_id`, `genome`, `source_gene_id`): maps each combined gene ID to its genome and original ID. Pass it to `kolach compare --gene-genome-map`.
- With `--add-specialisations`: `kolach_specialisations.tsv`, `kolach_metabolic_pathways.tsv`, `kolach_kegg_modules.tsv`, `kolach_product_refined.tsv`, `kolach_specialisation_assessment.tsv`, `kolach_cazy_substrates.tsv` (and the module matrix with `--write-matrices`), concatenated. These already have a `genome` column; gene IDs inside them (e.g. `genes` in the CAZy table) are each genome's own IDs. Per-tool tables, GraftM markers and the specialisation metadata stay in `genomes/<genome>/`; run `kolach specialise --annotation-dir kolach_output/genomes/<genome>` to re-evaluate one genome.

`--genome-id` and `--gene-genome-map` are for a single input FASTA and are rejected with several. A single FASTA, given directly or as the only FASTA in a directory, is annotated in `--output-dir` itself, as before.

#### Run manifest

When the workflow succeeds, `annotate` writes `kolach_run.json` to `--output-dir`. It records the kolach version, the command line and workflow settings, the path and SHA-256 of each input FASTA, the databases used (each download manifest; KOfam `ko_list` SHA-256; the eggNOG database version; the DeepKOALA release and model; the dbCAN, GraftM and KEGG module caches when used), the versions of the packages and executables the run called, and the SHA-256 of each main output. Large database files (KOfam profiles, eggNOG and DIAMOND databases) are recorded by size and modification time rather than hashed. The manifest is deleted when a run starts and rewritten only on success, so if it is present, it describes the outputs next to it.

A gzipped protein FASTA is decompressed to a temporary `input_proteins.faa` in the output directory (in `genomes/<genome>/` with several genomes), which the tools read and which is deleted when they finish.

Key options:
- `--protein-fasta` / `--genome-fasta`: Input protein FASTA(s), or nucleotide genome FASTA(s), as files or directories (mutually exclusive; `--genome-fasta` runs `pprodigal -p meta` before annotation; several FASTAs are annotated together as described above).
- `--databases`: Annotation databases to run (default: all of kofam, eggnog, deepkoala and dbcan found in `--database-dir`).
- `--prodigal-chunksize`: Sequences per `pprodigal` chunk (`-C`) with `--genome-fasta` (default: auto-sized to `ceil(contigs / threads)`, capped at `2000`).
- `--deepkoala-model`: `full` (complete proteins, default) or `frag` (metagenomic fragments).
- `--device`: Compute device for DeepKOALA (`auto`, `cpu`, or `cuda`).
- `--batch-size`: Batch size for DeepKOALA inference (default: `64`).
- `--eggnog-mode`: Search mode (`diamond` [default] or `mmseqs`).
- `--eggnog-sensmode`: DIAMOND sensitivity mode (default: upstream sensitive iterative search).
- `--eggnog-min-bitscore` / `--eggnog-max-evalue`: eggNOG retention thresholds (default: `60.0` / `1e-5`).
- `--eggnog-filter-multi`: Resolve multi-KO orthology groups (`disambiguate` [default] or `none`).
- `--conflict-strategy`: Adjudication for disjoint tool calls (`multiple` [default] or `priority`).
- `--skip-bitscore-heuristic`: Disable the KOfam sub-threshold rescue heuristic.
- `--heuristic-bitscore-fraction`: Fraction of the KOfam profile threshold used to rescue below-threshold hits (default: `0.75`).
- `--heuristic-e-value`: Maximum E-value for KOfam hit rescue consideration (default: `1e-5`).

### 3. Standalone Table Integration

Pre-computed annotation tables can be integrated directly:

```bash
kolach integrate \
    --protein-fasta proteins.faa \
    --kofam-table kolach_output/kofam_annotations.tsv \
    --deepkoala-table kolach_output/deepkoala_annotations.tsv \
    --eggnog-table kolach_output/eggnog_annotations.tsv \
    --output-file kolach_annotations.tsv \
    --evidence-file kolach_evidence.tsv \
    --database-dir /path/to/databases
```

When `--protein-fasta` is given, gene IDs (the first token of each header) must be unique; duplicates are rejected.

### 4. Running on Slurm

`annotate` and `download` can run as one small controller job that submits heavy steps as separate Slurm jobs. These include `predict_genes` (when `--genome-fasta` is used), kofam, eggnog, deepkoala, dbcan, graftm, and the associated database downloads. Integration, pathways, specialisation, and the KEGG hierarchy and module downloads run inside the controller.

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

With `--executor slurm`, `--threads` sets the controller's CPUs for the light steps. Each tool's CPUs, memory and walltime come from the bundled profile `src/kolach/workflows/profiles/slurm/config.yaml`; for example, eggNOG gets 16 CPUs, 64 GB and 12 h, and KOfam gets 8 CPUs, 32 GB and 6 h. To change them, copy that file into a directory, edit it, and pass the directory with `--slurm-profile`. A custom profile should give every tool `set-threads` and `mem_mb`: a missing tool gets `--threads` CPUs and Snakemake's small default memory. The profile's `default-resources` are kept, and `--slurm-account` / `--slurm-partition` take precedence over it. `slurm_extra` may not set options the executor manages itself (such as `--qos`, `--mem`, `--time` or `--comment`); kolach rejects those before submitting.

Notes:
- Run from a directory on a shared filesystem. Snakemake keeps its state in `.snakemake/` there, and job logs go to `.snakemake/slurm_logs/`.
- Each run writes its config to a uniquely named file in `<output-dir>/.kolach/` (or `<database-dir>/.kolach/` for downloads), where the submitted jobs read it. The file is removed when the run ends.
- Submitted jobs inherit the controller's environment, so activate the kolach environment before calling kolach.
- When the controller itself runs as a Slurm job, the plugin warns `You are running snakemake in a SLURM job context. This is not recommended`. This setup works, and it keeps the controller off the login node. The alternative is to run the same command on a login node inside `tmux`/`screen`.
- Give the controller enough walltime for the whole run. If the controller job is cancelled or reaches its walltime, kolach cancels the jobs it submitted. This only works when the batch script starts kolach with `exec`, as in the example: without it, Slurm kills kolach together with the batch shell, and the submitted jobs keep running until you `scancel` them.
- Slurm usually stops the controller before Snakemake removes its lock, so the re-run fails with `LockException`. First check that no controller is still running for that directory (`squeue -u $USER`), and `scancel` any leftover kolach jobs. Then remove the stale lock with `rm -r .snakemake/locks` in the run directory and re-run; it resumes from finished outputs.
- The Slurm executor needs `snakemake-executor-plugin-slurm`, which is included in `environment.yaml`.

### 5. Comparing Groups of Genomes

`kolach compare` tests which features are present more often in some groups of genomes than in others. It is a Python port of anvi'o's [`anvi-compute-functional-enrichment-across-genomes`](https://anvio.org/help/main/programs/anvi-compute-functional-enrichment-across-genomes/) and uses the same statistics. If you use it, please cite Shaiber, Willis et al. (2020), *Genome Biology* 21:292, [doi:10.1186/s13059-020-02195-w](https://doi.org/10.1186/s13059-020-02195-w).

```bash
kolach compare \
    --annotation-table kolach_output/kolach_annotations.tsv \
    --gene-genome-map gene_genome_map.tsv \
    --groups groups.tsv \
    --features ko pathway cazy specialisation module \
    --database-dir /path/to/databases \
    --metabolic-pathways-table kolach_output/kolach_metabolic_pathways.tsv \
    --modules-table kolach_output/kolach_kegg_modules.tsv \
    --output-dir kolach_compare
```

Inputs:
- `--annotation-table`: one `kolach_annotations.tsv` that covers every genome, for example from a single `annotate` run on several genomes.
- `--gene-genome-map` (TSV with `gene_id` and `genome` columns, such as the `kolach_gene_genome_map.tsv` a multi-genome `annotate` run writes) or `--genome-column` (a column of the annotation table; default `genome`) assigns genes to genomes.
- `--groups`: an anvi'o groups-txt file: a TSV with a header row, genome names in the first column (any header, e.g. `item`), and a `group` column. At least two groups are required. Genomes without a group are not compared, but, as in anvi'o, a feature found only in them is still reported with no presence in any group (score 0, p-value 1), and it counts towards the q-values. With `--include-ungrouped`, those genomes are compared as an extra group named `UNGROUPED`. This option is kolach's own: anvi'o's `--include-ungrouped` has no effect in its across-genomes program.
- `--features` (default `ko`):
  - `ko`: KOs in `--ko-column` (default `accepted_ko`).
  - `pathway`: KEGG pathway maps (`[PATH:...]` entries of `ko00001.json`; BRITE groups are not counted). A genome has a pathway if at least one of its KOs is in it, so this shows which pathways a group has any genes for, not which ones are complete. Needs `--database-dir`; `ko00001.json` is downloaded there if missing.
  - `cazy`: dbCAN HMM families and subfamilies in `dbcan_id` (needs an annotation run with dbCAN).
  - `specialisation`: pathways with `called = True` in `kolach_metabolic_pathways.tsv` from `annotate --add-specialisations` or `specialise`.
  - `module`: KEGG modules with `called = True` in `--modules-table`. Supply one explicit call per module for every annotation genome, with the same module inventory across genomes.
- `--qlambda`: maximum lambda for q-value estimation, in [0.05, 1) (see below).

For each feature type, kolach writes to `--output-dir`:
- `kolach_compare_<feature>_occurrence.tsv`: `feature`, `description`, `associated_groups`, then `p_<group>` (fraction of the group's genomes that have the feature) and `N_<group>` (number of genomes in the group) for each group.
- `kolach_compare_<feature>_enrichment.tsv`: the same rows with `enrichment_score`, `unadjusted_p_value` and `adjusted_q_value`, sorted by `enrichment_score` (highest first).
- `kolach_compare_metadata.json`: groups, excluded genomes, input checksums, and the q-value settings used for each feature type.

Features are identified by their ID (KO, pathway map, CAZy family). anvi'o's across-genomes program groups functions by their name instead, so KOs that share a definition become one row there.

Statistics (as in anvi'o's `anvi-script-enrichment-stats`):
- Each feature is tested with the Rao score test of a binomial GLM (`present ~ group`). With a single group factor, the statistic equals Pearson's chi-square for the group × present/absent table, with (number of groups − 1) degrees of freedom. A feature that is in all genomes, or in none, gets score 0 and p-value 1.
- p-values are converted to Storey q-values (R `qvalue`, smoother estimate of pi0 with 3 degrees of freedom), separately for each feature type. The lambdas run from 0.05 to `--qlambda` (default: the smaller of 0.95 and the largest p-value) in steps of 0.05. If pi0 cannot be estimated, lambda 0.2 alone is tried; if that also fails, q-values are `NA`. If the largest p-value is below 0.05, the command stops and asks for `--qlambda`.
- `associated_groups` lists the groups in which the feature's frequency is higher than across all compared genomes (anvi'o's `get_enriched_groups`; `-` if none). anvi'o's across-genomes program instead lists every group in which the feature occurs.
- kolach computes the score statistic exactly. R's `glm` stops iterating at a tolerance of 1e-8, so anvi'o's scores can differ from kolach's by a few 1e-4 (relative), and very small p-values by up to about 1e-2 (relative). With a tighter tolerance, R gives kolach's values. Rows with equal scores are ordered by feature ID. `tests/compare_validation/` compares the two implementations.

---

## Consensus & Integration Workflow

`kolach` reconciles multi-tool outputs into `{output_dir}/kolach_annotations.tsv` (gene-level summary) and `{output_dir}/kolach_evidence.tsv` (long-form provenance).

### Integration Logic

1. **Confidence Gating & Disambiguation**: Hits must meet method thresholds to count as confident votes (KOfam bit score $\ge$ profile threshold, DeepKOALA probability $\ge$ threshold, eggNOG bit score $\ge$ 60 and E-value $\le$ 1e-5). Sub-threshold predictions are tracked as candidates. Each eggNOG multi-KO seed group is disambiguated independently; singleton and overlapping-group support is preserved.
2. **Consensus by Confident Call Count (3, 2, 1, 0)**:
   - **3 Confident Calls**: All 3 agree $\rightarrow$ `unanimous`. Exactly 2 agree $\rightarrow$ `majority` (the 3rd unselected call is preserved in `alternative_kos`). All 3 differ $\rightarrow$ disjoint conflict.
   - **2 Confident Calls**: Both agree $\rightarrow$ `majority` (or `unanimous` if only 2 tools were run). Disagree $\rightarrow$ disjoint conflict.
   - **1 Confident Call**: Supported by another tool's sub-threshold candidate $\rightarrow$ `single_tool_with_candidate`; sole call $\rightarrow$ `single_tool`.
   - **0 Confident Calls**: 2 independent sub-threshold candidates agree $\rightarrow$ `dual_candidate`. KOfam heuristic rescue $\rightarrow$ `single_tool` (`evidence = kofam(rescued)`). Otherwise $\rightarrow$ `unannotated`.
3. **Conflict Resolution (`--conflict-strategy`)**:
   - `multiple` *(default)*: Assigns `consensus_level = conflict`, sets `accepted_ko = '-'`, and records all conflicting KOs in `alternative_kos`.
   - `priority`: Assigns `consensus_level = conflict_priority`, selecting the top tool's KO (`kofam > eggnog > deepkoala`) for `accepted_ko` and moving unselected KOs to `alternative_kos`.
4. **Strict Single-KO Policy**: Downstream pathway tools require single-KO calls. `accepted_ko` strictly contains exactly one KO (or `-` if unannotated, multi-KO, or conflicting). Confident minority/dropped calls and corroborated but unresolved candidates are retained in `alternative_kos`; all unselected heuristic-rescued KOfam assignments are also retained, even without cross-tool support. Other uncorroborated sub-threshold candidates are not.

> **Tied majority**: When multiple KOs each have majority support but no single KO is agreed on by a dominant set of tools (e.g. kofam calls {K1, K2}, deepkoala calls {K2}, eggNOG calls {K1}, so K1 and K2 each have 2 of 3 votes), the gene is still classified `majority`, but `accepted_ko = '-'` and every tied KO is routed to `alternative_kos` under the strict single-KO policy.

### Workflow Diagram

```mermaid
flowchart TD
    Start["Gene Predictions<br/>(KOfam, DeepKOALA, eggNOG)"] --> Count{"Confident calls<br/>meeting thresholds?"}

    %% 3 calls
    Count -->|"3 calls"| C3{"Agreement?"}
    C3 -->|"3 agree"| Unanimous["consensus_level: unanimous"]
    C3 -->|"2 agree"| Majority["consensus_level: majority<br/>(3rd KO → alternative_kos)"]
    C3 -->|"0 agree"| Conflict{"--conflict-strategy"}

    %% 2 calls
    Count -->|"2 calls"| C2{"Agreement?"}
    C2 -->|"2 agree"| Maj2["consensus_level: majority<br/>(unanimous if 2 tools run)"]
    C2 -->|"0 agree"| Conflict

    %% Conflict resolution
    Conflict -->|"multiple (default)"| ConfM["consensus_level: conflict<br/>(accepted_ko = '-', all to alternative_kos)"]
    Conflict -->|"priority"| ConfP["consensus_level: conflict_priority<br/>(accept top tool: kofam > eggnog > deepkoala)"]

    %% 1 call
    Count -->|"1 call"| C1{"Candidate support<br/>from other tool?"}
    C1 -->|"Yes"| SingleCand["consensus_level: single_tool_with_candidate"]
    C1 -->|"No"| Single["consensus_level: single_tool"]

    %% 0 calls
    Count -->|"0 calls"| C0{"Sub-threshold / Rescue?"}
    C0 -->|"2 candidates agree"| DualCand["consensus_level: dual_candidate"]
    C0 -->|"KOfam rescued"| Rescued["consensus_level: single_tool<br/>(evidence: kofam(rescued))"]
    C0 -->|"None"| Unannotated["consensus_level: unannotated<br/>(accepted_ko = '-')"]
```

### Consensus Categories (`consensus_level`)

| Level | Description | Output Routing |
| :--- | :--- | :--- |
| `unanimous` | All active methods confidently share support for one or more KOs. | Single shared KO is accepted; multiple shared KOs remain alternatives. |
| `majority` | At least 2 methods confidently share support for one or more KOs. | Single agreed KO is accepted; tied KOs remain alternatives. |
| `single_tool_with_candidate` | 1 confident call set corroborated by another tool's candidate. | Single confident KO is accepted; ambiguous confident KOs remain alternatives. |
| `single_tool` | Exactly 1 confident method (or KOfam rescue) without corroboration. | Single KO is accepted; ambiguous KOs remain alternatives. |
| `dual_candidate` | Sub-threshold candidates from at least 2 methods agree. | Single agreed KO is accepted; multiple corroborated KOs remain alternatives. |
| `conflict` | Disjoint calls under `multiple` (default). | `accepted_ko` = `-` (`alternative_kos` = all conflicting KOs) |
| `conflict_priority` | Disjoint calls evaluated by method hierarchy. | A single top-tool KO is accepted; an ambiguous top-tool set remains unresolved in alternatives. |
| `unannotated` | No method produced a confident or corroborated assignment. | `accepted_ko` = `-` (`alternative_kos` = `-`) |

---

## Output Schemas

### 1. Gene Summary Table (`kolach_annotations.tsv`)

| Column | Description |
| :--- | :--- |
| `gene_id` | Protein identifier from FASTA (preserves input order). |
| `accepted_ko` | Accepted single KEGG Orthology identifier (`-` when unannotated, conflicting, or multi-KO). |
| `alternative_kos` | Unresolved confident calls, disambiguated eggNOG KOs, corroborated candidate KOs, or unselected heuristic-rescued KOfam assignments. |
| `definition` | Official KEGG functional definition for `accepted_ko`. |
| `alternative_definition` | Functional definitions corresponding to `alternative_kos`. |
| `consensus_level` | Classification status (`unanimous`, `majority`, `single_tool`, `conflict`, etc.). |
| `evidence` | Methods and candidates supporting the assignment. |
| `kofam_ko` | Confident KO(s) assigned by KOfam (or `-`). |
| `kofam_score_type` | Applicable profile score type (`full` or `domain`). |
| `kofam_bit_score` | KOfam bit score (selected by score type); multi-KO rows use comma-separated `KO:value` pairs. |
| `kofam_evalue` | KOfam E-value (selected by score type); multi-KO rows use comma-separated `KO:value` pairs. |
| `kofam_assignment` | KOfam assignment type (`threshold` or `rescued`). |
| `kofam_threshold` | KOfam bit score threshold; multi-KO rows use comma-separated `KO:value` pairs. |
| `deepkoala_ko` | Confident KO meeting DeepKOALA threshold (or `-`). |
| `deepkoala_candidate_ko` | Raw candidate KO predicted by DeepKOALA. |
| `deepkoala_score` | DeepKOALA probability; multi-KO rows use comma-separated `KO:value` pairs. |
| `deepkoala_threshold` | DeepKOALA threshold; multi-KO rows use comma-separated `KO:value` pairs. |
| `eggnog_ko` | Confident filtered KO(s) meeting score and E-value cutoffs (or `-`). |
| `eggnog_candidate_ko` | Raw candidate KO(s) predicted by eggNOG. |
| `eggnog_bit_score` | eggNOG bit score; multi-KO rows use comma-separated `KO:value` pairs. |
| `eggnog_evalue` | eggNOG E-value; multi-KO rows use comma-separated `KO:value` pairs. |

Values in multi-KO `KO:value` metric fields use six significant digits; unavailable values are written as `-`.

### 2. Evidence Table (`kolach_evidence.tsv`)

Long-form table with one row per gene $\times$ KO $\times$ method, preserving full provenance:

| Column | Description |
| :--- | :--- |
| `gene_id` | Protein identifier. |
| `ko` | Specific KEGG Orthology identifier. |
| `method` | Annotation method (`kofam`, `deepkoala`, or `eggnog`). |
| `bit_score` | Full-sequence alignment bit score. |
| `e_value` | Full-sequence alignment E-value. |
| `domain_bit_score` | Domain bit score for HMM methods. |
| `domain_e_value` | Domain E-value for HMM methods. |
| `score_type` | Threshold score type (`full`, `domain`, or `seed_hit`). |
| `bit_score_threshold` | Bit score cutoff for method (`0.75 * threshold` for rescued KOfam, profile cutoff for primary KOfam, min bitscore for eggNOG, `-` for DeepKOALA). |
| `e_value_threshold` | E-value cutoff for method (`1e-5` for rescued KOfam and eggNOG, `-` for primary KOfam and DeepKOALA). |
| `deepkoala_probability` | DeepKOALA prediction probability score. |
| `deepkoala_threshold` | DeepKOALA confidence threshold. |
| `eggnog_shared_seed_hit` | Boolean indicating whether eggNOG alignment metrics are shared across multiple candidate KOs (`True` for multi-KO eggNOG rows, `False` otherwise). |
| `original_status` | Pre-consensus status (`threshold_passing`, `heuristic_rescued`, `below_threshold`, `unknown`). |
| `cross_method_status` | Per-hit outcome (`accepted`, `heuristic_rescued`, `rescued`, `disambiguated_retained`, `disambiguated_dropped`, `alternative`, `conflict`, `unresolved_multi_ko`, `below_threshold_unrescued`, `unselected`). `rescued` is a corroborated below-threshold KO retained as accepted or alternative; `heuristic_rescued` also labels KOfam rescues retained as alternatives; `unselected` covers other hits not retained in consensus. |
| `consensus_level` | Gene-level support pattern (`unanimous`, `majority`, `single_tool`, etc.); it does not by itself guarantee a unique `accepted_ko`. |
| `supporting_methods` | Other methods corroborating this specific KO. |
