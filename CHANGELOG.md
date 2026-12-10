# Changelog

## Unreleased

### Added

- `kolach check`: preflight diagnostic command (`-D/--database-dir`,
  `-y/--slurm-profile`, `-J/--json`) verifying Python/package versions, external
  executables, GPU/CUDA availability, database completeness, KEGG cache
  validity, and Slurm profile configuration (exit codes 0=pass, 1=warn, 2=fail).
- `kolach export`: exports Kolach consensus annotations to `kegg-mapper`,
  `anvio` (with optional `-I/--anvio-gene-map`), `fasta`, `gff3`, and `genbank`
  formats (`-a/--annotation-dir`, `-t/--annotation-table`, `-f/--formats`,
  `-A/--include-alternatives`, `-F/--gff`, `-p/--protein-fasta`, `-c/--contigs`,
  `-g/--genomes`).
- Per-genome QC summary table (`annotations/kolach_genome_summary.tsv`) written
  at the end of every `kolach annotate` run (via `summarize_genomes` localrule),
  reporting total/annotated genes, consensus-level counts, `dbcan_genes`,
  called KEGG modules/EMERGE pathways/CAZy substrates, and joined `--metadata`
  columns, alongside a compact stderr QC summary.
- Minimal genome-sheet input (`-Z/--genome-sheet` on `kolach annotate`, mutually
  exclusive with `-p`/`-g`): accepts a TSV with `genome` plus either
  `genome_fasta` or `protein_fasta` (relative paths resolved against the
  sheet's directory; works for single-row and multi-row sheets).
- Gene prediction options for `kolach annotate` (`pyrodigal`):
  `-O/--prodigal-mode {meta,single}` (default `meta`), `-J/--translation-table`
  (`auto` or valid Prodigal genetic code integer), and `-w/--closed-ends`.
- Per-genome metadata attachment (`--metadata`): supported on `annotate` (`-z`),
  `specialise` (`-m`), `report` (`-M`), and `plot-genome` (`-M`) to join
  external metadata (e.g. CheckM2, GTDB) into `kolach_genome_summary.tsv`,
  specialisation tables, and HTML reports.
- `kolach compare`: added `--features cazy-substrate` (testing called substrates
  from `metabolism/kolach_cazy_substrates.tsv`, auto-discovered via
  `-d/--annotation-dir` or explicit `-C/--cazy-substrates-table`),
  `-d/--annotation-dir` auto-discovery for all tables, and `-z/--metadata` +
  `-l/--group-column` as an alternative to `-g/--groups`.
- `kolach download -M/--eggnog-mmseqs` downloads and verifies the eggNOG MMseqs2
  database alongside DIAMOND (for `annotate --eggnog-mode mmseqs`), plus
  `-n/--dry-run` on both `download` and `annotate` (`-N`).
- Supplementary eggNOG annotation columns (`eggnog_pfams`, `eggnog_cog_category`,
  `eggnog_ec`, `eggnog_preferred_name`) retained in `kolach_annotations.tsv`.
- Interactive report enhancements: `kolach annotate -L/--add-genome-plot` to
  build the circular genome plot during annotation, multi-genome comparison and
  diagnostic views in `kolach_pathways.html`, and `kolach report -C/--compare-dir`
  to overlay `kolach compare` enrichment results onto KEGG maps.
- `kolach annotate` runs several genomes at once: `--protein-fasta` and
  `--genome-fasta` take several FASTAs or directories of them. Each FASTA is
  a genome named after its file and annotated on its own, exactly as a run on
  that FASTA alone would be, so adding genomes never changes another genome's
  results. Combined tables (`annotations/kolach_annotations.tsv`,
  `annotations/kolach_evidence.tsv` with `<genome>__<gene>` IDs and embedded
  `genome`/`source_gene_id` columns, plus combined `metabolism/` tables with
  `--add-specialisations`) are written to `--output-dir`.
- `kolach annotate` writes `kolach_run.json` after a successful run: kolach
  and tool versions, command and settings, input FASTA checksums, database
  releases (download manifests, `ko_list` checksum, eggNOG database version,
  DeepKOALA release) and output checksums.
- KEGG module completeness in `specialise` and `annotate --add-specialisations`:
  `kolach_kegg_modules.tsv` reports per-genome reaction coverage, KO coverage,
  strict step completeness and calls from a `kegg_modules.json` cache that
  `kolach download` fetches from the KEGG REST API (`-U/--include-signature`,
  `-W/--write-matrices` on both `annotate` and `specialise`). `kolach compare
  --features module` tests called modules across genome groups
  (`--modules-table`).
- `kolach download -K/--refresh-kegg` re-downloads `ko00001.json` and
  `kegg_modules.json`; `--databases` is optional with it. The old files stay
  in place if the download fails, and each file is refreshed independently.
- `kolach download` reruns a download only when its files are missing
  (Snakemake `--rerun-triggers mtime`), so upgrading kolach no longer
  re-fetches files that are already present.

### Changed

- Removed `-G/--gene-genome-map` from `annotate`, `specialise`, `report`,
  `plot-genome` and `compare`: each input FASTA is one genome. Annotate several
  genomes together (one FASTA per genome, or `--genome-sheet`) to get the
  embedded `genome` column the other commands read.
- Step-first output layout for `kolach annotate`: final outputs are grouped one
  level deep under `annotations/`, `metabolism/`, `visualizations/`, `genes/`,
  and `tools/` (with per-tool intermediates removed by default unless
  `-K/--keep-tool-outputs` is passed, and multi-genome intermediates staged in
  temporary `.per_genome/<genome>/` directories).
- Replaced `pprodigal`/`prodigal` with `pyrodigal` (`pyrodigal>=3.0.0`) for
  in-process prokaryotic gene prediction (`-C/--prodigal-chunksize` is kept as
  a deprecated no-op). The bundled Slurm profile keeps `predict_genes` at
  8 CPUs, 32 GB RAM and 120 min (enough for assemblies up to ~2.7 Gbp) and
  adds `download_eggnog_mmseqs`.
- Removed `kolach`'s direct `pandas` dependency (`pyproject.toml`,
  `environment.yaml`, and `src/kolach/analysis/integrate.py`): tool table
  parsing, numeric/E-value coercion, pathway annotation, and integration now
  use Polars and Python stdlib. Outputs match the frozen oracle's fixtures and
  real-data runs byte for byte. Two edge cases now differ from the pandas
  reader, both corrections: an eggNOG `##` comment line after a quoted
  multi-line field no longer drops the next row, and scores written with 16 or
  more significant digits are rounded correctly instead of to pandas' nearest
  approximation.
- Improved `kolach annotate --add-genome-plot` validation error for protein
  inputs (including `protein_fasta` genome sheets) to direct users to
  `kolach plot-genome -a <output-dir> -F <genes.gff> [-c <contigs.fna>]`.
- Source modules are grouped into subpackages: `kolach.analysis`
  (`integrate`, `compare`), `kolach.kegg` (`maps`, formerly `kegg_maps`;
  `pathways`), `kolach.report` (`viewer`, formerly `report`; `genome_layout`,
  formerly `report_genome`; bundled `data/`), `kolach.run` (`genomes`,
  `manifest`) and `kolach.utils` (`tables`, `download`). Python imports of
  the old module paths must be updated; commands, flags and outputs are
  unchanged. Workflow rule files are named after their rule
  (`integrate_annotations.smk`, `annotate_pathways.smk`, `build_report.smk`,
  `specialise_genomes.smk`). Rerunning `annotate --genome-fasta` in an
  output directory made by an earlier version reruns gene prediction and
  every tool after it once, because the `predict_genes` rule's code changed
  (Snakemake reruns a rule whose code changed). `--add-report` also rebuilds
  the report once. Results are the same.
- A gzipped protein FASTA (`--protein-fasta proteins.faa.gz`) now works: it
  is decompressed once to `input_proteins.faa` in the output directory and
  every tool reads that. Before, DeepKOALA and the KOfam step failed on it.
- With `--deepkoala-release latest`, DeepKOALA now reruns when a newer
  release is downloaded (the resolved release's manifest is a rule input),
  and `--add-pathways` reruns when `ko00001.json` is refreshed.
- Rerunning `annotate` on an output directory from an earlier version reruns
  some steps once, because their rule code or inputs changed: DeepKOALA,
  integration, pathways, GraftM and specialisation (KOfam, eggNOG and dbCAN
  are not rerun). With a gzipped protein FASTA, every tool reruns once,
  because it now reads the decompressed copy.
- DeepKOALA's model link in the environment is replaced atomically, so
  concurrent DeepKOALA jobs (one per genome) cannot fail switching releases.

- Downloaded files get the permissions the umask gives a normal write
  instead of owner-only (0600), so a shared database directory stays
  readable by the group.

- Pathway coverage corrects three AnnoGuild behaviours. Wholly absent
  reactions now count in the KO-coverage denominator (their smallest
  alternative); a reaction with evidence is still scored only on its
  alternatives that have evidence. An AND containing an OR group with no evidence keeps that group as a missing slot
  instead of zeroing the route's KO coverage. A pathway is called only when one
  route meets both thresholds, and the reported coverages and route describe
  that route (the passing route with the highest KO, then reaction, coverage;
  if none passes, the same ranking over all routes). 12 of the
  1,485 captured AnnoGuild calls change, all from True to False; the old
  scorer is kept as a frozen test oracle.
- KO integration now builds its hit, summary and evidence tables in Polars.
  Python callers receive an `Integration` named tuple. Use `result.summary`
  and `result.evidence` for the two Polars DataFrames. Each cell contains
  its TSV text, including `-` for missing values. Integer-only numeric columns
  can now use float text (`100.0`).
- Removed the per-record integration helpers `adjudicate_gene`,
  `annotate_evidence_records`, `build_gene_summary_row`, `disambiguate_eggnog`,
  `export_tables`, `extract_deepkoala_records`, `extract_eggnog_records`,
  `extract_kofam_records`, `format_metric_value`, `make_evidence_record`,
  `read_eggnog_tsv` and `select_kofam_scores`.
- Table reading and processing use polars instead of pandas (`kolach.tables`,
  compare, specialisation, CAZy, dbCAN, GraftM, KOfam, DeepKOALA conversion);
  pathway annotation keeps pandas. Validation for that earlier migration is
  recorded in `tests/polars_migration_validation/`.
  Against pandas, a million-row `kolach compare` is 33% faster but peaks at
  about twice the memory.
- Table reading, writing and bulk processing use pandas throughout
  (`kolach.tables`). Every table is still checked for duplicate or missing
  column names and records of the wrong width (a streaming `csv` pass) and
  read as literal text; outputs, error messages and public return types are
  unchanged (`tests/pandas_migration_validation/`). Loading a million-row
  annotation table for `kolach compare` takes 38% less time and 83% less peak
  memory; integration export is 32% faster.
- The KOfam search runs HMMER 3.4 through pyhmmer (`pyhmmer==0.11.0`, as
  dbCAN pins) instead of an `hmmsearch` subprocess. Profiles are shared across
  `--threads` cores, so a genome's search is about 3x faster (19.7 to 6.6 min
  on 8 CPUs); output is byte-identical (`tests/kofam_pyhmmer_benchmark/`).
- `annotate --databases` defaults to every annotation database already
  downloaded in `--database-dir`.
- Every CLI option has a single-letter short flag.
- `annotate --add-specialisations` now computes marker refinements (GraftM)
  and CAZy substrates (dbCAN) itself. `--markers`, `--cazy-product` and
  `specialise --product` were removed from the CLI; the Python API keeps the
  legacy imports for parity checks.
- The genome is named after the protein FASTA by default (`--genome-id`
  overrides it). `dbcan` is added to `--databases` automatically.
- `kolach specialise` re-evaluates a finished `--annotation-dir` into a
  separate `--output-dir`.
- Specialisation settings travel in the JSON workflow config.

### Added

- `annotate --genome-fasta` predicts genes with `pyrodigal` (originally
  `pprodigal`, default `-O meta`) before annotation.
- GraftM marker refinement (`methods/graftm.py`): proteins are placed only
  when the package's KO is their accepted or alternative KO; placements are
  interpreted by an exact lookup of every package clade. `kolach download
  --databases graftm` installs a reproducible, checksum-pinned bundle of the
  eight EMERGE packages plus the public mmoX package. Each protein gets at
  most one function; proteins placed among non-target homologues (sHMO, NO
  dismutase) lose their accepted gate KO.
- CAZy substrate calls (`metabolism/cazy.py`) from Kolach's dbCAN family/EC
  pairs using DRAM2's current rules (dram-rules `3257b86`): the common sheet plus
  the gut, aquatic and eng_sys sheets' own substrates (host glycans, β-glucans,
  marine algal polysaccharides, galactomannan). Sixteen polymer groups feed the
  guild labels (provisional grouping; peptidoglycan and oligomers excluded);
  every substrate is reported in `kolach_cazy_substrates.tsv`, with a
  signature-only comparison label.
- GraftM installed in the kolach environment via pip, keeping HMMER 3.4.

### Corrected

- Integration checks that summary and evidence destinations refer to different
  files before writing. This also protects an existing output reached through
  a symlink or hard link.
- Mixed-tool evidence retains all digits of integer scores above `2**53`.
  For example, an eggNOG score of `9007199254740993` is written as
  `9007199254740993.0` in both summary and evidence when DeepKOALA is present.
- Integration parses E-values with correct floating-point rounding. For
  example, an eggNOG hit with E-value `1e-23` now passes an inclusive
  `1e-23` cutoff when its bit score qualifies. The old parser rounded that
  input up and rejected the hit. See
  [integration validation](tests/polars_integrate_validation/RESULTS.md).
- AnnoGuild substring matching called every rdsrA/rdsrB placement dsrA/dsrB
  and the mmoX outgroup (`Homologues_mmoX`) mmoX, and let one protein be
  refined by several paralogous packages.
- The temporal-paper lookup mapped bare `Root` placements in any package to
  norB, and qNor clades to norB; qNor now maps to norZ (K045611). `Nod`
  (NO dismutase) placements are excluded.

## Earlier — metabolic specialisation development branch

### Added

- Offline `kolach specialise` and `annotate --add-specialisations`.
- Explicit genome grouping by ID, annotation column, or gene/genome map.
- Pinned AnnoGuild rules: 225 reactions and 55 pathways.
- Commented expression/count evaluator replacing graphs and process pools.
  No new dependencies required.
- Legacy product and four-column guild outputs, plus separate evidence,
  assessment and reproducibility reports.
- Refined marker and verified CAZy product imports; existing-product mode.
- Example data, expected tables, walkthroughs, source attribution and parity tests.

### Corrected

- Missing comma concatenating K04480 and K14082.
- Methylotrophic classifier names not matching h2_dependent/h2_independent.
- Methanotrophy exclusion now applies to both methanogenesis evidence branches.
- Renamed misleading ko_fdh helper; retained its actual monooxygenase evidence.
- Signature graph nodes merging sibling OR groups under an AND: expressions now
  enforce independent strict signature groups.
- Explicit Boolean parsing replaces identity-based tests.
- Snakemake all is explicitly the default target to request final outputs.
- Removed tests/ from .gitignore so regression tests are tracked normally.
- Specialisation workflow parameters now trigger regeneration when genome
  grouping changes; supplemental files are read through their resolved paths.
- Numeric-looking genome IDs such as `001` survive Snakemake config parsing
  and child-job execution without losing leading zeros.

### Compatibility and limits

- Preserved 0.7/0.6 thresholds, partial reaction presence, repeated KO
  occurrences, original priorities, empty cells and None detected.
- All 1,485 captured default pathway comparisons agree with the frozen
  AnnoGuild scorer; kolach's corrected coverage changes 12 of them (above). Example products and
  corrected-classifier tables agree byte-for-byte. Comammox signature diagnostics
  intentionally differ where the old graph merged nodes.
- Missing CAZy/refinement assessments are reported separately; KO-only outputs
  cannot reproduce calls depending on unavailable supplemental evidence.
- GraftM/dbCAN execution, raw taxonomy interpretation and raw CAZy distillation
  are outside this change. Supply interpreted marker/verified CAZy results.
- Initial fixtures executed unmodified legacy code with minimal adapters;
  independent verification with actual upstream libraries is now complete.

### Final validation — 2026-10-05

- Imported the verified bundle on `dev/metabolic-specialisation` and merged
  the existing post-base `main` commit's comments and regression tests into
  development. `main` remains at `db5a5ce`.
- Full unittest discovery in the normal editable Kolach environment: 89 tests
  passed (61 tracked tests plus 28 pre-existing local tests in the untracked
  `tests/test_fixes.py`). Includes 28 specialisation tests and a real optional
  Snakemake regression test for numeric IDs and genome-grouping reruns.
- Pinned AnnoGuild checkout `291b2329`: all 1,485 captured pathway calls and
  coverage/signature diagnostics independently verified with actual pandas,
  numpy, networkx, click, graphviz and pytest imports, without source adapters.
- Standalone full example legacy tables match expected outputs byte-for-byte;
  small-rule default and relaxed-threshold examples and existing-product mode
  also pass. Editable imports work without reinstalling.
- Wheel build and extracted-wheel execution pass; the installed package includes
  reaction/pathway definitions, manifest, GPL license and specialisation workflow.
- Snakemake 9.26.1 dry run and controlled execution pass using captured KOfam
  annotations, actual integration, marker/CAZy imports and all five reports.
  Unchanged inputs are up to date; changed grouping schedules regeneration.
  External annotation tools and live database downloads were not exercised.
- Python compilation and Git whitespace checks pass.
