# pandas table pipeline: parity, timing and memory

Branch `feature/pandas-table-pipeline`, from `main` at
`c3592cf6d66db71523fe662cb3a46a71af52d204`. All candidate measurements are of
the uncommitted working tree on that commit. The baseline is an immutable
`git archive` of the branch point, in `baseline/src` (ignored).

## Summary

| Acceptance criterion | Result |
| --- | --- |
| Public APIs, scientific results, output contracts | 12 parity scenarios byte-identical; full suite 243 tests OK; integration oracle unchanged |
| Million-row KO loading/aggregation: ≥25% lower median runtime | **−38.3%** (11.72 s → 7.23 s) |
| Million-row KO loading/aggregation: ≥50% lower peak memory | **−83.3%** (2,078 → 348 MiB) |
| Integration export measurably faster | **−32.4%** (1.43 s → 0.97 s) |
| Total integration: no regression > 5% | **−11.1%** (3.91 s → 3.48 s) |

## Parity (`parity.py`)

Each scenario runs in two fresh processes, one per implementation
(`PYTHONHASHSEED=0`). Every file each one writes must be byte-identical,
including a `returns.json` that records public return values and exceptions:
- **Return values:** types, dtypes and order where order is a contract.
- **Exceptions:** type and message.

The only normalisation is the checkout path inside specialisation metadata,
where bundled rule files are recorded by absolute path; their SHA-256 sums are
still compared.

Final run, Slurm job 57866899: all 12 scenarios identical.

| Scenario | Covers |
| --- | --- |
| `read_tsv_probes` | 25 reader probes: BOM, CR/CRLF, blank and whitespace-only lines, leading blank line, header-only, duplicate and empty header names, short and extra fields, quoted tabs/newlines/quotes, unterminated quote, literal `NA`/`None`/`False`/`001`/`1e5` |
| `compare_public` | `read_groups`, `read_genome_features` (all four feature types; map, column and alternative-KO variants), `assign_groups`, `occurrence_rows`, `enrichment_rows` on SynComm |
| `compare_runs` | `compare_groups` on SynComm: all features, include-ungrouped, `qlambda`, alternative KOs |
| `compare_edge` | Leading-zero and NA-like genome/gene names, repeated and six-digit KOs, first usable description, unannotated and ungrouped-only genomes, malformed and whitespace dbCAN fields, Boolean call variants |
| `compare_errors` | 40 malformed inputs: missing or duplicate pairs, bad or multiple KOs, first-failing-row ordering, bad groups, maps and calls, `qlambda` limits |
| `integrate_syncomm` | Three-tool integration, with dbCAN overview and evidence, priority strategy and the bundled examples; adapter records and the native eggNOG table |
| `integrate_edge` | Score-type and assignment variants, `inf`, `-0.0`, NaN, huge and tiny values, integer columns, duplicate-hit ties, multi-KO eggNOG rows, comments/metadata, upstream-filtered DeepKOALA |
| `subnormal_flush_to_zero` | Integration and comparison after importing pyhmmer, which enables flush-to-zero in the process (as a Snakemake run can) |
| `specialise_syncomm` | `specialise` with markers and dbCAN CAZy, genome column, genome ID, imported products; `read_annotations`, `marker_summary`, `add_markers`, `read_gene_pairs`, `read_product` |
| `specialise_edge` | Malformed annotations, markers (refined, excluded, conflicts, unknown), maps and products, and their errors |
| `pathways_syncomm` | `annotate_pathways` on accepted and alternative KOs, NA-like cells, existing hierarchy columns |
| `methods_tables` | Real `ko_list`, GraftM placements, taxonomies and gating; the KOfam writer (replayed hits); DeepKOALA CSV→TSV (5 variants); dbCAN `parse_outputs` on native files rebuilt from SynComm source rows, `read_summary`/`read_evidence`, alias collisions; `check_gene_genome_map` |

`tests/test_integration_parity.py` (frozen oracle `tests/reference/integrate_db5a5ce.py`, unchanged) passes.

## Timing and memory (`benchmark.py`)

Each sample is a fresh process for one implementation, run on the same
allocation. Implementations alternate, and the first of each pair alternates
between repeats. Each input is read once before timing (warm cache).

- **Timer scope:** the timer covers structural validation, parsing,
  conversion, processing and writing.
- **Import cost:** importing Kolach (about 1.0–1.3 s, the same for both) is
  reported separately and excluded from the timer.
- **Memory:** peak memory is the worker's `VmHWM`, imports included.
- **Samples:** 5 per implementation and task.

Environment:
- **Software:** Python 3.11.16, pandas 2.2.3, numpy 2.4.6.
- **Allocation:** OSC Pitzer, PDS0325, 16 GB. OSC raised the request to 5 CPUs
  for that memory; every worker is single-threaded.
- **Jobs:** `ko_features` in job 57866899; all other tasks in job 57867338.

| Task | Rows | Baseline s | Candidate s | Change | Baseline MiB | Candidate MiB | Change |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| KO loading/aggregation (`read_genome_features`) | 29,327 | 0.345 | 0.273 | −20.8% | 181 | 156 | −14.2% |
| | 100,000 | 1.155 | 0.747 | −35.3% | 315 | 166 | −47.3% |
| | 1,000,000 | 11.717 | 7.233 | **−38.3%** | 2,078 | 348 | **−83.3%** |
| `compare_groups`, KO (complete command) | 29,327 | 0.732 | 0.653 | −10.9% | 193 | 156 | −19.0% |
| | 100,000 | 1.531 | 1.165 | −23.9% | 343 | 171 | −50.2% |
| | 1,000,000 | 11.745 | 7.767 | −33.9% | 2,078 | 557 | −73.2% |
| `compare_groups`, all four features | 29,327 | 0.950 | 0.994 | +4.6% | 208 | 168 | −19.4% |
| | 100,000 | 1.825 | 1.638 | −10.2% | 358 | 194 | −45.7% |
| `integrate_annotations` (three tools, writes both tables) | 29,327 | 3.909 | 3.477 | −11.1% | 652 | 292 | −55.2% |
| `export_tables` alone | 29,327 | 1.434 | 0.969 | **−32.4%** | 603 | 286 | −52.6% |
| `specialise` (markers + dbCAN CAZy) | 29,327 | 0.758 | 0.619 | −18.4% | 197 | 179 | −9.2% |
| `annotate_pathways` | 29,327 | 0.784 | 0.681 | −13.1% | 221 | 210 | −4.7% |

Million-row KO samples (seconds):
- **Baseline:** 11.70, 11.79, 11.71, 11.72, 11.73.
- **Candidate:** 7.23, 7.28, 7.23, 7.17, 7.24.

Complete-process wall time including startup: 13.93 → 9.19 s.

About 55% of the candidate's million-row time (≈4 s) is the deliberate
streaming `csv.reader` structural pass, which checks the width of every record
of the 32-column table. The pandas parse of the four needed columns takes
≈2.3 s.

The all-feature SynComm comparison is ≈40 ms slower. At that size its fixed
costs, such as building the KEGG pathway link table, outweigh the savings; it
is 10% faster at 100,000 rows.

## Differences found and fixed during review

An adversarial review compared old and new behaviour with A/B scripts and a
reader fuzzer (10k+ cases). The table records each difference it found and how
it was resolved. All are now identical; regression tests are in
`tests/test_tables.py`.

| Difference | Inputs affected | Resolution |
| --- | --- | --- |
| A bare-CR line ending next to a blank line made pandas shift a row's fields | Corrupt files only | Files with a bare CR or a NUL byte are read from the csv module's records |
| pandas ends a field at a NUL byte | Corrupt files only | Same fallback |
| numpy formats subnormal floats differently once pyhmmer enables flush-to-zero | Integration run in the same process as the KOfam search | Writers use the exact historical per-value formatters (`str` for integration, `repr(float(v))` for compare) |
| Pathway dictionaries from `read_genome_features` came back in a different order | Valid input, public API | Fixed |
| `occurrence_rows` row dictionaries had a different key order | Valid input, public API | Fixed |
| Error precedence: the "map or column" check ran before the table read | Malformed calls | Fixed |
| Zero-row tables raised `KeyError` instead of the old message | Markers, rules, CAZy pairs, `ko_list` | Fixed |
| A leading blank line was accepted as a header | Malformed files | Fixed |
| The dbCAN `Malformed dbcan_id` message gained quotes | Malformed files | Fixed |
| An empty product matrix lost its genomes | Product with no pathway columns | Fixed |
| `write_records` wrote NaN as empty and dropped extra keys | Latent; no current caller passes either | Now writes through `csv.DictWriter`, as before |

## Remaining, intentional differences (malformed input only)

**Structural validation in four readers.** Four readers never checked
structure before:
- `kofam.read_profiles`
- `graftm.gate_genes`
- `graftm.package_lineages`
- `cazy.read_gene_pairs`

They now apply the standard checks. A ragged or duplicate-header file gets a
`ValueError`. Before, it crashed with `AttributeError`/`KeyError` or returned
rows with `None` fields.

The real `ko_list` (28,387 records), anvi'o's `ko_list.txt`, all GraftM
taxonomies and all Kolach annotation tables pass these checks unchanged.

**DeepKOALA CSV→TSV conversion.** The conversion now also validates structure.
It drops blank lines, which the old line-by-line copy kept. DeepKOALA writes
with `DataFrame.to_csv` and fixed columns, so neither case occurs in its
output.

**Dictionary order with multiple KOs per cell.** With `ko_column` set to a
multi-KO column such as `alternative_kos`, the KOs inside one cell are now
inserted in sorted order. The old order followed Python set iteration, which
varies between processes. Values, and every output file, are unchanged.

## Reproduce

```bash
source /fs/ess/PDS0325/bioinformatic_tools/miniforge3/bin/activate kolach
cd tests/pandas_migration_validation
mkdir -p baseline candidate
git -C ../.. archive c3592cf src | tar -x -C baseline
git -C ../.. rev-parse c3592cf > baseline/COMMIT
git -C ../.. archive ba8d27e src | tar -x -C candidate
git -C ../.. rev-parse ba8d27e > candidate/COMMIT
python parity.py                    # writes work/parity.json
sbatch run_benchmark.sh             # parity, then benchmark; work/benchmark.json
```

`fixtures.py` derives the scaled 100,000- and 1,000,000-row tables from the
SynComm run, extending genome identities per copy. Without SynComm it
generates a synthetic community instead. Large fixtures, outputs and job logs
are ignored. The earlier assessment in `tests/table_processing_assessment/` is
untouched.
