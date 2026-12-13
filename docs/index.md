# kolach

**Genome annotation targeting KEGG Orthologies (KOs).**

`kolach` provides unified workflows to download databases, predict genes, and assign KEGG Orthology (KO) identifiers to protein sequences using three complementary methods, then reconcile their outputs into a single consensus table with full provenance:

- **KOfam**: Profile HMM searches with bitscore thresholds and heuristic rescue. The search runs HMMER 3.4 through `pyhmmer`, sharing profiles across `--threads` cores (results match `hmmsearch --tblout` exactly; see `tests/kofam_pyhmmer_benchmark/`).
- **DeepKOALA**: Deep learning GRU models for complete (`full`) or fragmented (`frag`) sequences.
- **eggNOG**: Orthology assignment via eggNOG orthologous groups using DIAMOND or MMseqs2, with supplementary Pfam, COG, EC, and preferred gene name annotations.

## Extended capabilities

- **CAZyme annotation (`--databases dbcan`)**: Runs dbCAN 5.2.9 family/subfamily HMM searches and CAZy DIAMOND searches, appends supplementary columns to the gene table, retains domain-level evidence in `kolach_evidence.tsv`, and summarizes hits in `dbcan_overview.tsv`. See [dbCAN / CAZy annotation](dbcan.md).
- **Metabolic specialisation (`--add-specialisations`)**: Evaluates AnnoGuild's EMERGE pathway rules and guild priorities on Kolach's KOs, refines shared KOs (`pmoA`/`amoA`, `dsrA`/`rdsrA`, `narG`/`nxrA`, ...) with lineage-aware GraftM placement, calls CAZy substrates from dbCAN using DRAM2's current rules, and reports KEGG module completeness. See [Metabolic specialisation](specialisation.md) and [KEGG module verification](kegg-module-verification.md).
- **Interactive HTML reports**: Self-contained, offline KEGG pathway / module / EMERGE / CAZy viewer (`kolach report` / `--add-report`) and circular genome plot (`kolach plot-genome` / `--add-genome-plot`).
- **Multi-genome runs & Slurm execution**: Annotate single or multiple genomes independently (from protein FASTAs, nucleotide genomes via `pyrodigal`, or a `--genome-sheet` TSV), locally or distributed across Slurm (`--executor slurm`).
- **Comparative enrichment & export**: Test functional enrichment across genome groups (`kolach compare`, porting anvi'o's enrichment statistics) and export to KEGG Mapper, anvi'o, annotated FASTA, GFF3, and GenBank (`kolach export`).

## Quickstart

```bash
# 1. Create the environment (conda or pixi)
conda env create -f environment.yaml
conda activate kolach

# 2. Verify tools and environment
kolach check

# 3. Download databases (add dbcan and graftm for --add-specialisations)
kolach download --database-dir /path/to/databases --databases kofam deepkoala eggnog

# 4. Annotate proteins or nucleotide genomes
kolach annotate \
    --protein-fasta proteins.faa \
    --database-dir /path/to/databases \
    --output-dir kolach_output \
    --threads 8
```

## Documentation guide

| Page | Contents |
| :--- | :--- |
| [Installation](installation.md) | Conda, Pixi, and pip installation, optional extras, `KOLACH_DB`, and `kolach check`. |
| [Usage](usage.md) | End-to-end workflows: database downloads, single/multi-genome annotation, Slurm execution, specialisation re-evaluation, group comparison, interactive reports, circular genome plots, and exports. |
| [CLI Reference](cli-reference.md) | Complete auto-generated reference of every `kolach` subcommand, flag, default, and choice. |
| [Consensus & Integration](consensus.md) | Multi-tool confidence gating, eggNOG disambiguation, conflict resolution, strict single-KO policy, and flowchart. |
| [Output Schemas](schemas.md) | Column-by-column definitions for `kolach_annotations.tsv`, `kolach_genome_summary.tsv`, and `kolach_evidence.tsv`. |
| [Metabolic Specialisation](specialisation.md) | EMERGE pathway rules, GraftM marker refinement, CAZy substrates, KEGG modules, and AnnoGuild guilds. |
| [dbCAN / CAZy Annotation](dbcan.md) | dbCAN 5.2.9 integration design, database assets, usage, and validation. |
| [KEGG Module Verification](kegg-module-verification.md) | Worked example of KEGG module completeness calculation (`M00009`). |
