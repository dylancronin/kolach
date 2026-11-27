# Worked check of KEGG citrate cycle completeness

KEGG module **M00009** has eight top-level steps. Several steps offer
alternative enzymes or complexes. Two of those complexes include optional
subunits, and one has a nested group of optional alternatives.
[KEGG M00009 definition](https://www.kegg.jp/entry/M00009)

## Input

The synthetic genome `demo` has one gene assigned to each of these KOs.

```text
K00031 K00174 K00175 K00177 K00239 K00240 K00242
K01647 K01676 K01681 K01902 K01903
```

`K00177` and `K00242` are optional in this example. `K00241` is required
by the observed succinate dehydrogenase complex and is missing. The genome has
no KO for the last step.

## Convert the KEGG definition and count the evidence

Top-level spaces give the eight steps shown below. Within a step, `+`
requires both components and commas give alternatives. The fourth and sixth
steps illustrate how optional components are removed. For example,
`K00239+K00240+K00241-(K00242,K18859,K18860)` requires the first three KOs.
Presence of `K00242` therefore cannot make up for the missing `K00241`.

| Step | Required expression after removing optional components | KOs present in the observed alternative | Reaction present | Strictly complete | Matched / required for KO coverage |
|---|---|---|---|---|---|
| 1 | `K01647,K05942,K01659` | `K01647` | Yes | Yes | 1/1 |
| 2 | `K01681,K27802,K01682` | `K01681` | Yes | Yes | 1/1 |
| 3 | `K00031,K00030` | `K00031` | Yes | Yes | 1/1 |
| 4 | `((K00164+K00658,K01616)+K00382),(K00174+K00175)` | `K00174`, `K00175` | Yes | Yes | 2/2 |
| 5 | `K01902+K01903,K01899+K01900,K18118` | `K01902`, `K01903` | Yes | Yes | 2/2 |
| 6 | `(K00234+K00235+K00236+(K00237,K25801)),(K00239+K00240+K00241),(K00244+K00245+K00246)` | `K00239`, `K00240` | Yes | No | 2/3 |
| 7 | `K01676,K01679,K01677+K01678` | `K01676` | Yes | Yes | 1/1 |
| 8 | `K00026,K00025,K00024,K00116` | None | No | No | 0/1 |

- **Reaction coverage is 7/8 (0.875).** Seven steps have at least one required KO.
- **KO coverage is 10/12 (0.8333333333333334).** Sum the matched and required
  counts for all eight steps. The wholly absent step 8 counts its smallest
  alternative, one KO, as missing. (AnnoGuild left absent steps out of the
  denominator, which would give 10/11.)
- **Strict step completeness is 6/8 (0.75).** Steps 6 and 8 are incomplete.
- **The module is called.** Reaction coverage clears 0.7 and KO coverage
  clears 0.6. The strict fraction is reported separately.

## Result from Kolach

These fields come from the row written to `kolach_kegg_modules.tsv`.

| genome | module_id | called | reaction_coverage | ko_coverage | strict_step_completeness | steps_needed |
|---|---|---|---|---|---|---|
| demo | M00009 | True | 0.875 | 0.8333333333333334 | 0.75 | 8 |

The report lists `K00241` and all four alternatives for the wholly absent
step in `missing_features`. The two optional KOs appear in neither the
supporting nor missing evidence.

Run the offline regression from the repository root. It constructs the input
above, calls `specialise()`, reads the actual TSV, and checks the values,
supporting and missing KOs, and the corresponding matrix cell.

```bash
PYTHONPATH=src python -m unittest \
  tests.test_kegg_modules.TestKeggCoverage.test_tca_worked_example_reports_hand_calculated_coverage -v
```
