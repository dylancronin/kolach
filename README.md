# kolach

**Genome annotation targeting KEGG Orthologies (KOs).**

`kolach` provides unified workflows to download databases, predict genes, and assign KEGG Orthology (KO) identifiers using three complementary methods, then reconciles their outputs into a single consensus table with full provenance:

- **KOfam**: Profile HMM searches with bitscore thresholds and heuristic rescue (HMMER 3.4 via `pyhmmer`, matching `hmmsearch --tblout` exactly).
- **DeepKOALA**: Deep learning GRU models for complete (`full`) or fragmented (`frag`) sequences.
- **eggNOG**: Orthology assignment via DIAMOND or MMseqs2, plus supplementary Pfam, COG, EC, and preferred gene names.

## Key Features

- **Multi-tool consensus with full provenance**: Strict single-KO `accepted_ko` calls, `alternative_kos`, KOfam heuristic rescue preservation, and long-form per-hit evidence (`kolach_evidence.tsv`). See [Consensus & Integration](docs/consensus.md).
- **CAZyme annotation (`--databases dbcan`)**: Runs dbCAN 5.2.9 family/subfamily HMMs and CAZy DIAMOND searches, appending summary columns and domain-level evidence. See [dbCAN / CAZy Annotation](docs/dbcan.md).
- **Metabolic specialisation (`--add-specialisations`)**: Evaluates AnnoGuild's EMERGE pathway rules and guild priorities, refines shared KOs (`pmoA`/`amoA`, `dsrA`/`rdsrA`, `narG`/`nxrA`, ...) with GraftM placement, calls CAZy substrates with DRAM2 rules, and computes KEGG module completeness. See [Metabolic Specialisation](docs/specialisation.md).
- **Interactive offline HTML reports**: Browse KEGG pathway maps (untangled or native layout), KEGG modules, EMERGE pathways, and CAZymes (`kolach report` / `--add-report`), or generate circular genome plots (`kolach plot-genome` / `--add-genome-plot`).
- **Multi-genome & Slurm execution**: Annotate directories of FASTAs or a `--genome-sheet` TSV independently per genome, locally or distributed across Slurm (`--executor slurm`), with nucleotide gene prediction via `pyrodigal`.
- **Comparative enrichment & exports**: Test group-level functional enrichment (`kolach compare`, porting anvi'o's enrichment statistics) and export to KEGG Mapper, anvi'o, annotated FASTA, GFF3, and GenBank (`kolach export`).

---

## Installation

### Conda / Mamba (recommended)

```bash
conda env create -f environment.yaml
conda activate kolach
```

### Pixi

```bash
pixi install
pixi run kolach --help
```

### Verify installation

```bash
kolach check
kolach check --database-dir /path/to/databases
```

For updating an existing environment, `pip` installation and optional extras (`kolach[deepkoala]`, `kolach[graftm]`), and setting `KOLACH_DB`, see [Installation](docs/installation.md).

---

## Quickstart

```bash
# Optional: set KOLACH_DB to omit --database-dir on subsequent commands
export KOLACH_DB=/path/to/databases

# 1. Download databases (add dbcan graftm for --add-specialisations)
kolach download --database-dir "$KOLACH_DB" --databases kofam deepkoala eggnog

# 2. Annotate proteins (or pass --genome-fasta for nucleotide genomes)
kolach annotate \
    --protein-fasta proteins.faa \
    --database-dir "$KOLACH_DB" \
    --output-dir kolach_output \
    --threads 8

# 3. Annotate a directory of genomes with specialisations and interactive reports
kolach annotate \
    --genome-fasta bins/ \
    --database-dir "$KOLACH_DB" \
    --output-dir kolach_output \
    --add-specialisations --add-report --add-genome-plot \
    --threads 8
```

---

## Subcommands

| Command | Purpose |
| :--- | :--- |
| `kolach download` | Download KOfam, eggNOG (DIAMOND / MMseqs2), DeepKOALA, dbCAN, GraftM, and KEGG caches. |
| `kolach annotate` | Predict genes (optional), run annotation tools, integrate consensus calls, and optionally run specialisations/reports. |
| `kolach integrate` | Reconcile pre-computed KOfam, DeepKOALA, eggNOG, and dbCAN tables directly. |
| `kolach pathway` | Annotate KO tables with KEGG BRITE categories, subcategories, and pathways. |
| `kolach specialise` | Re-evaluate EMERGE pathways, KEGG modules, CAZy substrates, and guilds from a finished run. |
| `kolach report` | Build the self-contained interactive KEGG / module / EMERGE / CAZy HTML viewer (`kolach_pathways.html`). |
| `kolach plot-genome` | Build an interactive circular genome plot (`kolach_genome_plot.html`) with SVG/PNG export. |
| `kolach compare` | Test functional enrichment across genome groups (KOs, pathways, modules, CAZymes, substrates, specialisations). |
| `kolach export` | Export annotations to KEGG Mapper, anvi'o, annotated FASTA, GFF3, or GenBank. |
| `kolach check` | Verify installed tool versions, GPU availability, database completeness, and Slurm profile. |

See the [CLI Reference](docs/cli-reference.md) for every flag, default, and choice, and [Usage](docs/usage.md) for full walkthroughs including [Slurm execution](docs/usage.md#4-running-on-slurm) and [multi-genome runs](docs/usage.md#several-genomes-in-one-run).

---

## Documentation

- [Home & Overview](docs/index.md)
- [Installation & Environment Check](docs/installation.md)
- [Usage & Workflows](docs/usage.md) (downloads, multi-genome runs, output layout, Slurm, `specialise`, `compare`, `report`, `plot-genome`, `export`)
- [CLI Reference](docs/cli-reference.md)
- [Consensus & Integration Workflow](docs/consensus.md)
- [Output Schemas](docs/schemas.md)
- [Metabolic Specialisation](docs/specialisation.md)
- [dbCAN / CAZy Annotation](docs/dbcan.md)
- [KEGG Module Completeness Verification](docs/kegg-module-verification.md)
- [Changelog](CHANGELOG.md)
