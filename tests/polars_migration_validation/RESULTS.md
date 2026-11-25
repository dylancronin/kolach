# polars table pipeline: parity, timing, memory and readability

Branch `feature/polars-table-pipeline`, from `feature/pandas-table-pipeline` at
`ba8d27e`. It replaces pandas with polars in Kolach's table layer
(`kolach.tables`) and in every module the pandas branch converted. `integrate.py`
and `pathways.py` keep pandas, because their public functions return pandas
DataFrames (`integrate_annotations`, `annotate_pathways`).

Three implementations are compared, each from its own source tree, in fresh
processes:

| Label | Source | Readers |
| --- | --- | --- |
| original | `c3592cf` (`baseline_original/src`, ignored) | csv module |
| pandas | `ba8d27e` (`baseline/src`, ignored) | csv scan + pandas |
| polars | this checkout | csv scan + polars 1.35.2 |
| polars-1thread | this checkout, `POLARS_MAX_THREADS=1` | as polars |

## Summary

| Question | Result |
| --- | --- |
| Outputs identical to pandas? | Yes: 12 scenarios, 142 files byte-identical, return values and error messages included |
| Outputs unchanged from the original? | Yes: the same 142 files byte-identical to `c3592cf` |
| Unit suite | 257 tests OK (Slurm job 57889828), including the Snakemake workflow tests |
| Speed vs pandas | **−32% runtime** loading a million-row annotation table; −20 to −33% for `compare` at 100k–1M rows; −16% `specialise`; integration and pathways unchanged (still pandas) |
| Memory vs pandas | **Higher**: 1,025 vs 348 MiB peak at 1M rows (+194%); still half of the original's 2,079 MiB |
| Readability (rubric /100) | **polars 79.5, pandas 71.5** (independent reviewer; polars 74.5 before acting on its suggestions) |

## Parity (`parity.py`)

The 12 scenarios of `tests/pandas_migration_validation/` (copied unchanged)
ran under all three implementations. Every written file, plus a `returns.json`
of public return values (types included) and exceptions (type and message),
was compared byte for byte: polars against pandas, and polars against the
original. All 12 are identical in both comparisons (on the login node, and
again in Slurm job 57889828 on the final code).

In addition, the adversarial review and its re-run after the fixes covered:

- `tables.read_table`: 22,000 fuzzed files (tabs, CR/LF/CRLF/bare CR, quotes,
  NUL, BOMs, Unicode separators, empty/duplicate headers, projections, `,` and
  `\t`, both encodings). polars matches an independent csv-module expectation
  in all 22,000. The only differences from pandas are 18 files where pandas
  raises `EmptyDataError` and polars, like the original, reads them.
- `compare` end to end: 1,500 + 600 random cases (odd group names such as
  `feature`, empty, tab, quote; quoted definitions; all four feature types;
  options). Output bytes, metadata, errors and the public functions were
  identical across original, pandas and polars, and with one polars thread.
- DeepKOALA CSV→TSV: 6,000 fuzzed CSVs; the 31 differences from pandas are all
  pandas crashing.
- 42 targeted API cases (thresholds, markers, products, maps, dbCAN summaries):
  identical to pandas except one deliberate new message (below).

## Timing and memory (`benchmark.py`)

Slurm job 57889828 (OSC Pitzer, 4 CPUs, 14 GB, PDS0325). Each sample is a
fresh process; implementations rotate so each goes first equally often; 5
samples each; medians shown. The timer covers validation, parsing, processing
and writing; imports are excluded (polars adds about 0.1 s: 1.39 vs 1.27 s).
Peak memory is the worker's VmHWM, imports included. pandas, numpy and the
original code are single-threaded; `polars` used 4 threads.

| Task | Rows | pandas s | polars s | change | polars-1thread s | change | pandas MiB | polars MiB | change |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| KO loading (`read_genome_features`) | 29,327 | 0.268 | 0.248 | −7% | 0.265 | −1% | 157 | 199 | +27% |
| | 100,000 | 0.729 | 0.567 | −22% | 0.620 | −15% | 167 | 278 | +66% |
| | 1,000,000 | 7.174 | **4.853** | **−32%** | 5.400 | −25% | 348 | 1,025 | +194% |
| `compare_groups`, KO | 29,327 | 0.774 | 0.695 | −10% | 0.697 | −10% | 157 | 228 | +45% |
| | 100,000 | 1.389 | 1.098 | −21% | 1.146 | −17% | 171 | 285 | +67% |
| | 1,000,000 | 8.598 | **5.803** | **−33%** | 6.427 | −25% | 557 | 1,179 | +112% |
| `compare_groups`, all four features | 29,327 | 1.162 | 1.036 | −11% | 1.025 | −12% | 169 | 256 | +52% |
| | 100,000 | 1.893 | 1.489 | −21% | 1.543 | −19% | 211 | 323 | +53% |
| `specialise` (markers + CAZy) | 29,327 | 0.697 | 0.586 | −16% | 0.615 | −12% | 179 | 260 | +46% |
| `integrate_annotations` (pandas in both) | 29,327 | 3.722 | 3.768 | +1% | 3.782 | +2% | 292 | 313 | +7% |
| `export_tables` (pandas in both) | 29,327 | 1.053 | 1.051 | 0% | 1.056 | 0% | 286 | 309 | +8% |
| `annotate_pathways` (pandas in both) | 29,327 | 0.760 | 0.788 | +4% | 0.780 | +3% | 210 | 233 | +11% |

Original-code medians for reference: KO loading 11.66 s / 2,079 MiB at 1M
rows; `compare_groups` KO 13.24 s / 2,078 MiB. Against the original, polars is
58% faster at 1M rows (pandas: 38%).

Million-row KO samples (s): pandas 7.25, 7.20, 7.14, 7.17, 7.17; polars 5.04,
4.87, 4.84, 4.80, 4.85; polars-1thread 5.43, 5.39, 5.40, 5.42, 5.39.

Where the time goes (single thread, million-row KO loading, 5.3 s in a
profile): the shared `csv.reader` structural pass is 3.6 s (68%), the byte
check for quotes/NUL/CR 0.3 s, polars' parse of the four needed columns 0.65 s
(pandas' parse takes about 2.3 s), and validation plus aggregation about
0.7 s. Most of polars' advantage is the parser; the structural pass, kept for
exact error behaviour, now dominates.

**Memory.** polars' peak is higher at every size. At the end of the million-row
tasks polars holds 840–940 MiB of anonymous memory against pandas' 196 MiB (file-backed
pages: 40 vs 34 MiB), so this is heap, not only the memory-mapped input
(during parsing, the mapped 266 MB file adds about 270 MiB of file-backed
pages). Per-column string buffers, intermediate frames and the allocator's
retained pages account for it. If peak memory matters more than runtime on
large inputs, pandas is the better choice here.

## What the review found and how it was resolved

An adversarial review agent compared polars with pandas and the original by
A/B scripts and fuzzing. Every finding was reproduced, fixed and covered by a
regression test in `tests/test_tables.py`:

| Finding | Inputs affected | Resolution |
| --- | --- | --- |
| `read_product` renamed an empty column name to `column_0` | Product with an empty header name | Frames built from dicts |
| `ColumnNotFoundError` instead of `KeyError` (escaped the CLI's error handler) | `ko_list` without `threshold`/`score_type`; marker table or CAZy pairs without `gene_id` | `tables.require_columns` raises the historical KeyError |
| KO descriptions taken from `definition` with another KO column | `--ko-column` other than `accepted_ko` while `definition` is the genome column | Descriptions only for `accepted_ko`, as before |
| A file holding only a BOM crashed polars | Empty or header-only files (`encoding='utf-8'`) | Zero-record tables never reach polars |
| One quote anywhere sent the whole file to the slow csv path | Real `ko_list` (4 mid-field quotes), any quoted file | Only a quote at the start of a field (the only place the csv module interprets it) triggers the csv path; the real `ko_list` now uses polars |
| Byte check 5 s on a 266 MB file (found while profiling) | Every large table | memchr-speed `in`/`count` checks before the regex: 0.3 s |

Remaining, intentional:

- A file in which a field *starts* with a quote is still read from csv-module
  records, which is about 2x slower than pandas for a million-row file (16 s vs
  9 s). polars' quote-aware mode is not used because it returns different
  values from the csv module on 99 of 5,900 well-formed quoted files in a
  dedicated fuzz (for example `"q""q""` and text after a closing quote). No
  Kolach annotation table has such a field; the small dbCAN evidence table
  (JSON `source_row`) does.
- `parse_table(columns=[...])` with a repeated column raises a clear
  `ValueError`; pandas raised `Length mismatch` (no caller passes one).
- `tables.write_table` writes NaN with the float formatter (`nan`), as the
  original writers did; pandas wrote `na_rep`. No output can contain NaN there
  (compare's statistics are finite).

## Readability

Two measures: an independent reviewer agent scored both variants against the
project's own readability requirements (`PANDAS_MIGRATION_PLAN.md`, "Human
readability requirements"), weighted to 100; and `code_metrics.py` counts
size and complexity.

| Criterion (weight) | pandas | polars |
| --- | ---: | ---: |
| Visible read → validate → normalise → process → write (15) | 8 | 8 |
| Meaningful intermediates, no mixed chains (15) | 7 | 8 |
| Focused functions, columns apparent, docstrings (15) | 7 | 8 |
| Direct table operations (10) | 7 | 8 |
| Scientific decisions named; parse once per value (10) | 8 | 8 |
| Few DataFrame↔records round trips (10) | 6 | 8 |
| Accurate comments about assumptions, not syntax (10) | 8 | 8 |
| Traceability of origins, checks and errors (10) | 7 | 8 |
| Library-specific cognitive load (5) | 5 | 7 |
| **Weighted total** | **71.5** | **79.5** |

The first polars draft scored 74.5. All eight of the reviewer's suggestions
were applied: `replace` renamed `lookup` (unmapped → null), shared
`repeated_rows` and `require_columns` helpers, explicit masks in the dbCAN
summary check, a plainer `_occurrence`, one pandas conversion in integration.

Where polars reads better: no index alignment (`by_accepted[gate.index]`,
MultiIndex reindexing, `.at[label]`); error rows are positions; pathway
presence is one join + `group_by(...).agg(last())`; plain dicts replace
Series↔dict wrapper pairs. Where pandas reads better: fewer
library-semantics helpers are needed (polars requires `strip`, `lookup`,
`repeated_rows` to keep csv-module semantics), and `maintain_order=True` must
be written on nearly every operation. Remaining suggestions are minor (split
`_occurrence`'s description step; name the eager Series in `_marker_summary`).

`code_metrics.py` (13 touched modules): SLOC 4,018 (pandas) vs 4,051
(polars); functions 212 vs 215; lambdas 29 vs 29; DataFrame-library calls 317
vs 315; longest method chain 5 vs 5. The two are the same size; the difference
is in idiom, not volume.

## Environment and deployment notes

- polars is not in the shared `kolach` environment. For this work it is
  pip-installed with `--user` into `userbase/` (ignored), visible only to
  processes given `PYTHONUSERBASE` (set by `common.py` and
  `run_benchmark.sh`). `pyproject.toml` and `environment.yaml` now list
  `polars>=1.30,<2`; real runs from this branch need it installed in the
  environment (Snakemake rules import `kolach.methods.kofam`, which imports polars).
- pandas stays a dependency (integration, pathways).

## Reproduce

```bash
source /fs/ess/PDS0325/bioinformatic_tools/miniforge3/bin/activate kolach
cd tests/polars_migration_validation
PYTHONUSERBASE=$PWD/userbase pip install --user polars==1.35.2          # once
mkdir -p baseline baseline_original candidate
git -C ../.. archive ba8d27e src | tar -x -C baseline
git -C ../.. rev-parse ba8d27e > baseline/COMMIT
git -C ../.. archive c3592cf src | tar -x -C baseline_original
git -C ../.. rev-parse c3592cf > baseline_original/COMMIT
git -C ../.. archive f27c210 src examples tests pyproject.toml | tar -x -C candidate
git -C ../.. rev-parse f27c210 > candidate/COMMIT
python parity.py           # work/parity.json
python code_metrics.py     # work/code_metrics.json
sbatch run_benchmark.sh    # parity, unit suite, benchmark; work/benchmark.json
```

Fixtures (`fixtures.py`) are regenerated from SynComm under `work/`. The
archived candidate supplies its own unit tests and example inputs.
