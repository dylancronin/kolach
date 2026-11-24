# `kolach compare` versus anvi'o

`check_against_anvio.py` runs `kolach compare` on synthetic genome sets and on the
six SynComm genomes, converts each kolach occurrence table to the input format of
anvi'o's `anvi-script-enrichment-stats` (anvio-9 environment, R qvalue 2.34.0), runs
that script, and compares the two outputs. The script also runs R qvalue directly
on q-value edge cases. Its R results are saved as the unit-test fixture
`tests/fixtures/compare_qvalue_reference.json`. Full numbers are in `validation.json`.

```bash
source /fs/ess/PDS0325/bioinformatic_tools/miniforge3/bin/activate kolach
PYTHONPATH=src python tests/compare_validation/check_against_anvio.py   # from the repository root
```

The script needs read access to the anvio-9 environment and to
`tests/annoguild_validation/syncomm/` (not tracked). It writes intermediate files to
`work/` (also not tracked). It runs on a login node in about a minute.

## Datasets

- `syn_<genomes>x<groups>_<features>`: random presence/absence. About 20% of the
  features have a group effect. Every genome also has an unannotated gene. In
  `syn_36x2_400_6ungrouped`, the last 6 genomes are not in the groups file and carry
  20 extra features of their own. These get rows with no presence in any group
  (score 0, p 1), as in anvi'o's `AggregateFunctions`.
- `syncomm_*`: `tests/annoguild_validation/syncomm/kolach_output` with
  `gene_genome_map.tsv`, using an arbitrary fixed 3-versus-3 split
  (Afacilis, Blathyri, Dlutea versus Gtundricola, Troseus, run1_barcode_06).
  With three genomes per group, no feature reaches q ≤ 0.05. These datasets check
  the real KO, `dbcan_id` and specialisation tables, not biology.

## Enrichment tables

The columns show the maximum relative difference between kolach and anvi'o. The
last column compares kolach with R `glm` run at a 1e-14 tolerance on each distinct
count pattern.

| Dataset | Features | score rel. | p rel. | q rel. | q ≤ 0.01 / 0.05 | Same significant sets | Tight-tolerance R, score rel. |
|---|---|---|---|---|---|---|---|
| syn_40x3_2000 | 1992 | 7.7e-05 | 8.1e-04 | 7.9e-04 | 208 / 269 | yes | 8.7e-08 (977 patterns) |
| syn_12x2_300 | 287 | 8.2e-05 | 1.4e-04 | 1.4e-04 | 0 / 8 | yes | 1.4e-08 (46 patterns) |
| syn_8x4_150 | 145 | 9.9e-05 | 3.6e-04 | 9.9e-05 | 0 / 0 | yes | 1.8e-08 (59 patterns) |
| syn_100x2_1000 | 998 | 5.2e-05 | 1.1e-03 | 1.1e-03 | 110 / 123 | yes | 5.2e-08 (653 patterns) |
| syn_36x2_400_6ungrouped | 418 | 3.7e-05 | 3.9e-04 | 3.9e-04 | 22 / 28 | yes | 1.3e-07 (153 patterns) |
| syncomm_ko | 4178 | 1.3e-05 | 1.1e-05 | 1.1e-05 | 0 / 0 | yes | — |
| syncomm_cazy | 194 | 1.3e-05 | 1.1e-05 | 1.1e-05 | 0 / 0 | yes | — |
| syncomm_specialisation | 30 | 1.3e-05 | 1.1e-05 | 1.1e-05 | 0 / 0 | yes | — |

The features, the counts of NA q-values (none in these datasets), and the features
called at q ≤ 0.01 and q ≤ 0.05 are the same in kolach and anvi'o for every dataset.

**Why the scores differ slightly.** kolach computes the Rao statistic in closed form,
as Pearson's chi-square. anvi'o computes it from an R `glm` fit, and R stops
iterating at `epsilon = 1e-8`. When a group has the feature in all or none of its
genomes, the fit has not fully converged at that point. With a tighter tolerance,
R converges to kolach's value:

| Counts (x / N per group) | R, epsilon 1e-8 (anvi'o) | R, epsilon 1e-12 | kolach |
|---|---|---|---|
| 0/3, 1/3 | 1.200015348 | 1.200000000098 | 1.2 |
| 38/100, 100/100 | 89.855631282 | 89.855072465506 | 89.8550724637681 |

The largest relative p-value differences (about 1e-3 here, and 4e-3 at p ≈ 3e-9 in
the independent review) occur for very small p-values, where a small score
difference is magnified. q-values follow the p-values. The script accepts score
differences up to 5e-4 relative and p/q differences up to 1e-2 against default R, and
requires agreement to 1e-6 with R at the tight tolerance.

## q-value cases (R qvalue directly)

| Case | kolach path | pi0 (R) | pi0 (kolach) | max q rel. |
|---|---|---|---|---|
| smoother | smoother | 0.876118 | 0.876111 | 8.2e-06 |
| smoother_qlambda | smoother | 0.833440 | 0.833442 | 2.3e-06 |
| smoother_short | smoother | 0.699529 | 0.699505 | 3.4e-05 |
| ties | smoother | 0.703239 | 0.703266 | 3.7e-05 |
| single_lambda | single_lambda | 0.237691 | 0.237691 | 2.3e-15 |
| unavailable_three_lambdas | unavailable | NA | NA | both NA |
| fallback_lambda_0.2 | fallback_lambda_0.2 | 0.818750 | 0.818750 | 4.3e-15 |
| qlambda_above_max_p | fallback_lambda_0.2 | 0.927419 | 0.927419 | 7.8e-16 |
| unavailable | unavailable | NA | NA | both NA |

- In the smoother cases, pi0 agrees to within about 3e-5. kolach chooses the
  smoothing parameter so that the spline has exactly 3 degrees of freedom; R's
  `smooth.spline(df = 3)` finds it with an approximate search. The paths without a
  spline match to floating-point precision.
- `ties` (p-values rounded to 0.01) first showed a pi0 of 0.588 against R's 0.703.
  R's `seq(0.05, 0.95, 0.05)` ends at exactly 0.95 because of a final
  `pmin(x, to)`, but 0.05 + 18 × 0.05 in floating point is 0.9500000000000001, so
  p-values of exactly 0.95 were left out of pi0(0.95). `r_seq` now applies the same
  clamp.
- `qlambda_above_max_p`: when `--qlambda` is larger than every p-value, R's `pi0est`
  counts with `tabulate(findInterval(p, lambda))`. That vector is too short, so the
  top lambdas get NA, `smooth.spline` fails, and anvi'o falls back to lambda 0.2.
  kolach first counted zeros there and smoothed them, which gave a much smaller pi0
  (found by the independent review). kolach now raises the same error and falls
  back the same way. The default maximum lambda can never be above max(p).
- `qvalue_reference.R` calls `qvalue(..., lfdr.out = FALSE)`, which skips the local
  FDR computation anvi'o also runs (the default, `lfdr.out = TRUE`). The q-values
  are the same either way.

## Independent review

A separate review agent read anvi'o's code (AggregateFunctions, the R script, and
the qvalue source) and kolach's code. It then ran its own datasets through both
implementations:

- unbalanced groups of 3, 17 and 40 genomes
- six groups
- features present in all genomes, and sparse features
- one genome per group
- 160 fuzzed p-value vectors, covering every q-value route

Results:

- Every score and p-value difference came from R's IRLS tolerance: at
  epsilon 1e-14, R agreed with kolach to about 2e-8.
- kolach and R took the same q-value route for all 160 vectors, with pi0 within 8e-5.
- The largest q difference came from `smooth.spline`'s approximate search: it
  reached df 3.000328. Running kolach's spline at that df reproduced R's pi0 to 1.5e-7.

The review found these issues, which are now fixed:

1. `--qlambda` above every p-value (see above).
2. Features found only in genomes without a group were dropped. anvi'o keeps them as
   all-zero rows, and they count towards the q-values.
3. Groups files had to use an `item` or `genome` header. Now, as in anvi'o, the
   first column holds the genomes, whatever its header.
4. The documentation was wrong in places: the tolerances were stated too tightly,
   the lfdr claim was unverified, grouping by ID rather than by function name was
   not mentioned, and it did not say that `--include-ungrouped` is kolach's own option.

Not covered: a full `anvi-compute-functional-enrichment-across-genomes` run from
anvi'o contigs databases. Building the occurrence table is plain counting and is
covered by `tests/test_compare.py`. In the occurrence table, kolach's
`associated_groups` lists the groups where the feature is more frequent than
overall. anvi'o's across-genomes program lists every group in which the feature
occurs (see the README).
