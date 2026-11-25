# KO integration in Polars

The reference is `f27c210`, the last revision with pandas integration. On
SynComm, the rewrite produced the same KO calls, alternatives, definitions,
consensus levels and evidence statuses for all 29,327 genes. Of the 70,548
KO evidence rows, the only changed cells were E-value text. The comparison
that also included dbCAN reproduced its supplementary annotations and evidence.

A separate check reused the matched KOfam, eggNOG and DeepKOALA tables
from the anvi’o validation. All 3,096 genes matched the saved accepted KO,
alternatives, consensus level and evidence label in FASTA order. All
1,577 anvi’o gene/KO pairs appeared among accepted and alternative KOs.

## Output comparison

Each implementation ran in a fresh process. The 120 cases cover SynComm,
dbCAN, tool subsets and consensus policies, FASTA ordering, threshold ties,
duplicate hits, scores above the exact integer range of Float64, signed zero,
malformed inputs, aliases, missing values and compressed files.

| Outcome | Cases | What was checked |
| --- | ---: | --- |
| Identical | 50 | 23 pairs of byte-identical output tables and 27 matching exception types and messages |
| E-value or integer text only | 69 | Both TSVs retained their headers, row order, field counts, quoting and line endings |
| Corrected cutoff decision | 1 | Seven specified decision or status cells changed for the single affected gene |
| Unexpected | 0 | All remaining cells matched |

Across the cases, 14,780,263 cells matched exactly, 132,182 E-values moved
one representable float, and 36 integer metrics gained a decimal suffix.
SynComm contributed 7,030 E-value corrections in the gene summaries and
12,706 in the evidence table. For example, input `1.5e-61` now appears as
`1.5e-61`. The reference wrote `1.4999999999999999e-61`.

An eggNOG hit with E-value `1e-23` and a sufficient bit score now passes
an inclusive cutoff of `1e-23`. The old parser rounded it one float above
that cutoff. A separate regression test exercises a DeepKOALA probability
of `0.89999999999999999` against a threshold of `0.9`. Score parsing retains
the reference's below-threshold result for DeepKOALA, KOfam and eggNOG.

The adapters use pandas to parse the three tool TSVs and their non-E-value
numeric inputs. This preserves missing-value tokens, implicit indices, padded
records, duplicate header handling and the original score rounding. Polars
handles the hit tables, summaries, evidence and export. The per-gene
disambiguation and consensus rules run in Python.

### Python API and unusual inputs

`integrate_annotations()` returns an `Integration` named tuple. Read
`result.summary` and `result.evidence` for Polars DataFrames containing
exactly the cell text written to each TSV, including `-` for missing data.

The old record extraction and decision helpers were removed. These were
`extract_kofam_records`, `extract_deepkoala_records`, `extract_eggnog_records`,
`read_eggnog_tsv`, `select_kofam_scores`, `make_evidence_record`,
`adjudicate_gene`, `disambiguate_eggnog`, `build_gene_summary_row`,
`annotate_evidence_records`, `format_metric_value` and `export_tables`.

Review also identified behavior specific to unusual Python arguments and
nonstandard headers. Finite `Decimal` and `Fraction` cutoffs can now be
accepted. A boolean or NumPy float32 eggNOG cutoff is rendered as the
corresponding Python float. When an input supplies both an upstream alias
and an internal column name for the same field, the upstream alias takes
precedence. This can allow a previously failing file to load. BOM-prefixed
eggNOG header fixtures still produced the same errors in both readers.

## Repository checks

The example `kolach integrate` invocation produced the same two TSVs as
the API. Ruff passed on the tracked Python sources and tests. Of the 259
unit and workflow tests, 258 passed in the full run. The remaining
Snakemake dry-run reached a read-only home cache before building its DAG.
It passed on rerun with `XDG_CACHE_HOME` set to a temporary directory.

## Readability

| Revision | Independent score out of 100 |
| --- | ---: |
| pandas reference | 51 |
| First rewrite | 73 |
| After first review | 82.5 |
| After structural parser and signed-zero fixes | 83 |
| Final rewrite | 85 |

Scores are reviewer judgments under the project's weighted readability
criteria. Earlier iterations had different reviewers. The final reviewer
credited explicit alias precedence, separate E-value and score parsing, and
keeping validated dbCAN evidence in a frame. The main remaining difficulty
is tracing positional decision rows to their output columns in `_decide_genes`.

| Measure for `integrate.py` | Reference | Rewrite |
| --- | ---: | ---: |
| Physical lines | 998 | 992 |
| Code lines, excluding comments, docstrings and blanks | 855 | 677 |
| Functions | 41 | 57 |
| Mean / largest function, code lines | 19.8 / 143 | 11.0 / 49 |
| Branch nodes, including comprehensions and Boolean operators | 245 | 187 |
| Tracked DataFrame method calls | 101 | 256 |

The size measures use the repository's AST and token counter. The final
score used the same nine criteria and weights as the earlier table
migration. [Metric definitions](../polars_migration_validation/code_metrics.py)
and [scoring rubric](../polars_migration_validation/RESULTS.md#readability).

## Performance

Each sample ran in a fresh process on a four-CPU OSC allocation with
Python 3.11.16, pandas 2.2.3 and Polars 1.35.2. The table reports
medians of five runs per implementation on node `p0048`. For SynComm,
reference and rewrite alternated in job `57895985`. At 4× and 10×,
the final rewrite was measured in job `57896616` against the five archived
reference timings from job `57895979` on the same node. The timed interval includes reading the inputs, resolving
calls, building both tables and writing both TSVs. Imports and warming the
input files were outside the timer. Peak memory is the process high-water
mark. The larger inputs repeat SynComm under distinct gene IDs.

| Genes | Evidence rows | Reference time | Rewrite time | Time reduction | Reference peak | Rewrite peak | Peak increase |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 29,327 | 70,548 | 4.22 s | 2.45 s | 42.0% | 244 MiB | 290 MiB | 19.0% |
| 117,308 | 282,192 | 16.28 s | 8.81 s | 45.9% | 737 MiB | 816 MiB | 10.7% |
| 293,270 | 705,480 | 48.76 s | 21.24 s | 56.4% | 1,722 MiB | 1,866 MiB | 8.3% |

All three scaled output comparisons had zero unexpected differences.
The raw five-sample series from the final measurements are in
`work/benchmark-final.json` on the validation host.

## Follow-up on decision-stage memory

On the 10× SynComm input, the process high-water mark of the published
Polars revision (`7a54ac1`) rose from 913 MiB at entry to `_decide_genes`
to 1,848 MiB on return. This was also the peak for the full run (OSC job
`57899944`). That revision held a Python dictionary for every hit.

The revised code joins hits to the FASTA/tool gene inventory in output
order, consumes one gene’s hits at a time, and converts decision and status
rows to Polars in batches of 8,192 genes. It formats each tool’s evidence
metrics before concatenating them so integer scores retain their digits.

| Median of three runs | Published Polars | With batched decisions |
| --- | ---: | ---: |
| Consensus stage | 11.91 s | 9.34 s |
| Process peak through consensus | 1,833 MiB | 1,188 MiB |
| Integration including both TSV writes | 24.16 s | 20.34 s |
| Whole-process peak | 1,833 MiB | 1,776 MiB |

Job `57900099` measured both implementations on node `p0116` with four
CPUs, alternating which ran first in each pair. Each sample used the
existing warmed `benchmark.worker(10, ...)` fixture in a fresh process. A
wrapper read `/proc/self/status` immediately before and after the consensus
stage and timed that call. The revised process reached its overall peak
later, while building the output tables. End-to-end time decreased 15.8%
and peak memory decreased 3.1% in this comparison. Both TSVs matched
`7a54ac1` byte for byte for 293,270 genes and 705,480 hits. The mixed-tool
integer correction has its own synthetic regression test. All 120 parity
cases passed with the same classifications as the original rewrite. The
full suite passed all 261 tests with a writable Snakemake cache (job
`57900172`).

## Reproduction at OSC

The real-data cases require the saved SynComm `proteins.faa` and tool
tables under `tests/annoguild_validation/syncomm/` and the shared Kolach
database. From the repository root, prepare the archived parser and use
the same Polars installation as the historical table migration.

```bash
source /fs/ess/PDS0325/bioinformatic_tools/miniforge3/bin/activate kolach
export PYTHONUSERBASE="$PWD/tests/polars_migration_validation/userbase"
XDG_CACHE_HOME="$(mktemp -d)" PYTHONPATH="$PWD/src" python -m unittest discover -s tests -v
cd tests/polars_integrate_validation
mkdir -p reference
git -C ../.. archive f27c210 src | tar -x -C reference
git -C ../.. rev-parse f27c210 > reference/COMMIT
sbatch run_benchmark.sh
```

For a comparison without timing, run `python compare_outputs.py` from this
directory. Per-case results go to `work/compare.json` and individual timing
and memory samples go to `work/benchmark.json`.
