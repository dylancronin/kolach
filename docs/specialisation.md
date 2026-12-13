# Metabolic specialisation

`kolach annotate --add-specialisations` predicts genome-level metabolism and
AnnoGuild's guild labels from Kolach's own outputs. It needs no manual inputs:

1. KO annotation and consensus (KOfam/eggNOG/DeepKOALA, as selected).
2. dbCAN, added automatically, for CAZy substrate evidence.
3. GraftM, which refines KOs shared by several functions (pmoA/amoA,
   dsrA/rdsrA, narG/nxrA, ...).
4. EMERGE pathway rules and AnnoGuild's guild priorities, per genome.
5. KEGG module coverage and calls from the selected KOs.

`kolach pathway` remains a separate gene-level KEGG BRITE lookup.

Code: `methods/graftm.py` (marker refinement), `metabolism/cazy.py` (CAZy
substrates), `metabolism/evaluate.py` (rule parsing and scoring) and
`metabolism/specialise.py` (inputs, classification, outputs). Bundled pathway
rules contain 225 reactions and 55 pathways, pinned to AnnoGuild commit
`291b232907e6568597178e21384ff0f964993a82`.

## 1. Run it

```bash
kolach download --database-dir kolach-db --databases kofam dbcan graftm
kolach annotate --protein-fasta MAG001.faa --database-dir kolach-db \
  --output-dir results --add-specialisations --threads 8
```

The genome is named after the FASTA file (`MAG001` here; `.gz` and one FASTA
suffix are removed). Use `--genome-id` to choose another name. For a FASTA
holding several genomes, give `--gene-genome-map` (columns `gene_id`, `genome`);
every gene must be mapped. Names are never guessed from gene IDs. Running a
directory of genome FASTAs in one call is planned.

`--add-specialisations` adds `dbcan` to `--databases` if it is missing, and a
gene/genome map is checked against the FASTA before any search starts.
It requires `kegg_modules.json` in the database directory. If the directory
predates the module cache, rerun `kolach download --database-dir kolach-db
--databases dbcan graftm` to fetch it. An existing cache is reused; to pick up
newer KEGG definitions, run `kolach download --database-dir kolach-db
--refresh-kegg`, which keeps the old cache if the download fails. The download
uses the KEGG REST API, which KEGG provides for academic use. Annotation and
re-evaluation read the cache offline.
[KEGG API](https://www.kegg.jp/kegg/rest/rest.html)
`environment.yaml` installs the GraftM tools (`graftM`, `pplacer`, `guppy`,
`hmmsearch`, `hmmalign`); update an existing environment with
`conda env update -f environment.yaml`. GraftM is pip-installed so HMMER stays
at 3.4; its bioconda recipe pins 3.2.1. pplacer is pinned to 1.1.alpha19. With
these, all recorded HMMER 3.2.1 placements were reproduced; pplacer 1.1.alpha23
moved a few borderline ones (see `tests/annoguild_validation/RESULTS.md`).

To re-evaluate a finished run, e.g. with other thresholds, without repeating
any search:

```bash
kolach specialise --annotation-dir results --output-dir results_ko05 --ko-threshold 0.5
```

It reads `kolach_annotations.tsv` (with its dbCAN columns) and
`kolach_graftm_markers.tsv`, reuses the genome grouping recorded by the annotate
run (or `--genome-id` / `--gene-genome-map`), and writes to a separate
`--output-dir` so the workflow's own reports are never overwritten.

### KEGG module completeness

Kolach uses the selected KO assignments before GraftM refinement for the
KEGG module report. Reaction coverage is the fraction of required steps with
some evidence. KO coverage is the fraction of required components present over
all required steps, scored as for EMERGE pathways (section 4). The default call requires reaction coverage of at least
0.7 and KO coverage of at least 0.6. In `specialise`, `--reaction-threshold`
and `--ko-threshold` apply to the EMERGE and KEGG evaluations.

`strict_step_completeness` is the fraction of required steps with all
components of at least one alternative present. Optional components and
`--` placeholders are excluded from the step count. Use `--include-signature`
to assess signature modules as well. A signature that references another
module uses that module's Boolean call. Use `--write-matrices` for a wide
Boolean matrix alongside the long-form report.

Standalone `specialise` reuses the cache path, `--include-signature` and
`--write-matrices` recorded in the source annotation directory. It stops if
the recorded cache is gone and warns if its SHA-256 digest has changed. Use
`--database-dir` to select a different cache or add module reporting to an
older run. The report records the cache path and digest in
`kolach_specialisation_metadata.json`.

The [worked citrate cycle example](kegg-module-verification.md) shows the
calculation for all eight steps and checks the resulting TSV row.

## 2. Which KOs count

Each gene contributes its `accepted_ko`. `alternative_kos` are not confirmed and
are not used directly; an alternative KO counts only after GraftM places the
protein in a functional clade (section 5).

```tsv
gene_id	accepted_ko	alternative_kos
gene_1	K00001	-
gene_2	K00003	-
gene_3	-	K00002
```

gives genome evidence `{K00001, K00003}`.

## 3. Reaction and pathway rules

The small included reaction example (`examples/specialisation/reactions.tsv`):

```tsv
pathway	reaction_id	definition
example_degradation	1	K00001+K00002
example_degradation	2	K00003
example_degradation	3	K00004
```

The pathway example (`examples/specialisation/pathways.tsv`):

```tsv
pathway	reaction	subpathway	signature_definition
example_degradation	1+2+3	all	K00001
```

The grammar supports `+`, comma-separated alternatives, and parentheses:

```python
parse_expression("(K00001+K00002),K00003")
# OR(AND(K00001, K00002), K00003)
```

One representation serves three different scoring policies:

| Context | Tokens | Interpretation |
|---|---|---|
| Reaction | KOs/refined IDs | Any evidence makes a reaction partially present; missing AND members (KOs or groups) count against KO coverage |
| Pathway | Reaction numbers | Each alternative route receives its own reaction and KO coverage |
| Signature | KOs/refined IDs | Strict AND/OR requirements |

Rules are parsed once per run. Invalid syntax, duplicate IDs, and missing
reaction references are rejected. The implementation uses expressions and count
combinations, with no graph library, graph rendering, process pool, or `eval`.

## 4. Coverage, using example evidence

Feed `{K00001, K00003}` into the three example reactions:

| Reaction | Required | Observed | Partial presence |
|---|---|---|---|
| 1 | K00001 + K00002 | K00001 | True |
| 2 | K00003 | K00003 | True |
| 3 | K00004 | None | False |

Reaction coverage is `2/3 = 0.6667`. KO coverage is `2/4 = 0.5`: two observed
KOs out of the four required by the whole route. The entirely absent reaction 3
stays in the denominator.
When a reaction has alternatives, KO coverage uses the combination of
alternatives across the route that gives the highest fraction, with one limit:
an OR group with evidence is scored only on its alternatives that have
evidence, because the genome most likely uses that enzyme. For
`K00148,(K03396+K00121+K01070)` with only K00121 found, the reaction counts
1/3 and reports K03396 and K01070 missing; the absent single-KO K00148 is not a
candidate. A wholly absent reaction or OR group counts its smallest
alternative (none of its KOs score, so the smallest keeps the route fraction
highest) and reports all of its KOs as missing.

Within a route, finding a gene lowers KO coverage only when it is the first
evidence for an alternative larger than the one previously counted. For
`(K00011+K00012+K00013+K00014+K00015),K00016`, finding K00011 replaces 0/1 with
1/5: the genome now appears to use the complex and lacks most of it. Outside
that case a route's KO coverage, and the call, can only rise. The reported
values can still drop when the reported route changes (below).

Default requirements are 0.7 reaction coverage and 0.6 KO coverage, so the call
is **False**. Run the included small example with the Python API:

```python
from kolach.metabolism.specialise import specialise
specialise("examples/specialisation/small_annotations.tsv", "small_output",
           reactions_file="examples/specialisation/reactions.tsv",
           pathways_file="examples/specialisation/pathways.tsv")
```

Expected product:

```tsv
genome	example_degradation-all
SMALL	False
```

With `reaction_threshold=0.66` and `ko_threshold=0.5` the call becomes True.
This demonstrates a threshold change; it is not a recommendation to alter the
scientific method.

A pathway is called when one route reaches both thresholds (and the signature,
if any, is present). The reported `reaction_coverage`, `ko_coverage` and
`ko_coverage_route` all describe the same route: the passing route with the
highest KO coverage, then reaction coverage, or, when none passes, the route
ranked the same way. Ties keep definition order. Because the reported route can
change when a gene is found, the reported coverages can drop. For example, an
uncalled pathway reports a failing route with KO coverage 0.9; a new gene makes
another route pass at 0.75, and that passing route is reported instead.

Legacy choices preserved:

- A multi-subunit reaction is partially present when any subunit is found.
- Repeated KOs in different reactions count separately.
- A required signature must pass regardless of coverage.

AnnoGuild choices corrected (AnnoGuild's scorer is frozen in
`tests/reference/annoguild_evaluate_6ced9d6.py`):

- AnnoGuild left wholly absent reactions out of the KO denominator. A single
  complete reaction gave KO coverage 1.0, and finding one subunit of a missing
  reaction added the whole complex to the denominator at once. AnnoGuild's
  rule of scoring an evidenced reaction on its evidenced alternatives is kept.
- In AnnoGuild, an AND containing an OR group with no evidence, such as
  `K02437+(K00282+K00283,K00281)+K00605+K00382` without gcvP, produced no
  candidates and set the route's KO coverage to 0. The group now counts as one
  missing slot.
- AnnoGuild took reaction coverage and KO coverage as independent maxima over
  routes, so a pathway could pass by combining two routes that each failed.

The `missing_features` report lists missing KOs in the reported route. For an
entirely absent reaction or OR group it lists all alternative candidates, not
only the one counted. With no evidence for the pathway it lists all pathway
candidates. A failed pathway that needs a refined feature is labelled
`unresolved_refinement` when a protein whose accepted KO is that feature's gate
KO got no GraftM decision (unresolved or no hit, and not refined by another
package), or when no marker table exists; otherwise it is `not_detected`.

## 5. Marker refinement with GraftM

Some KOs cover several functions. EMERGE GraftM packages place a protein in a
curated tree, and the clade names its function. Refined features use AnnoGuild's
encoding (shared KO + 0/1); they are not official KOs.

| Package | Gate KO | Functions (feature IDs) |
|---|---|---|
| amoA_pmoA | K10944 | pmoA K109440 / amoA K109441 |
| amoB_pmoB | K10945 | pmoB K109450 / amoB K109451 |
| amoC_pmoC | K10946 | pmoC K109460 / amoC K109461 |
| narG_nxrA | K00370 | narG K003700 / nxrA K003701 |
| narH_nxrB | K00371 | narH K003710 / nxrB K003711 |
| dsrA | K11180 | dsrA K111800 / rdsrA K111801 |
| dsrB | K11181 | dsrB K111810 / rdsrB K111811 |
| norZ_norB | K04561 | cNor: norB K045610 / qNor: norZ K045611 |
| mmoX_sMMO | K16157 | mmoX K16157 |

The method follows the temporal-paper workflow
(`GraftM-analysis/update_annotations.R`), not AnnoGuild's `process_graftm.py`:

- **Gating.** A protein is placed with a package only if the gate KO is its
  accepted KO or one of its alternative KOs. AnnoGuild placed every protein with
  every package, letting a package's HMM classify unrelated enzymes.
- **Exact lookup.** Every clade of every package is listed in
  `metabolism/data/graftm_placements.tsv` with its function, or a reason it has
  none. Placements are matched exactly by (package, placement). Installing the
  packages checks that the packages and the table list the same clades.
- **One function per protein.** Paralogous packages (dsrA/dsrB, narG/narH,
  amoA/B/C) can all place one protein when their KOs are among its
  alternatives. The package gated by the accepted KO wins and the others are
  `superseded`; if no accepted-gated package refines it, competing refinements
  are all `unresolved`.
- **Effect on evidence.** A refined accepted KO is replaced by its feature
  (K10944 becomes K109440). A protein confirmed from an alternative KO gains the
  feature beside its accepted KO. A protein placed among non-target homologues
  (`excluded`: the mmoX outgroup `Homologues_mmoX`, i.e. sHMO homologues, and
  `Nod`, nitric oxide dismutase) loses its accepted gate KO, so it no longer
  supports e.g. methanotrophy. Unresolved and unplaced proteins change nothing:
  the shared KO stays, and rules needing a refined feature ignore it. mmoX is
  the exception by design: its feature is its own KO (K16157), so an accepted
  K16157 that GraftM cannot place still counts, as in AnnoGuild; only an
  outgroup placement removes it.

Unresolved placements: the root and `unknown*`/`Unknown` clades.

Corrections relative to earlier code:

| Source | Problem | Now |
|---|---|---|
| AnnoGuild substring matching | `"dsrA" in "Root; rdsrA; …"`, so every rdsrA/rdsrB became dsrA/dsrB (249 of the 1,414 dsrA/dsrB placements in the temporal paper's `emerge_all_read_tax.tsv`) | rdsrA/rdsrB |
| AnnoGuild substring matching | `Root; Homologues_mmoX` (outgroup) became mmoX | excluded |
| AnnoGuild (all proteins placed) | One protein could be refined by several paralogous packages | one function per protein |
| AnnoGuild substring matching | Clades absent from the EMERGE set (e.g. `NarG_Archaea`) worked only if a substring happened to match | every clade listed |
| Temporal-paper lookup | Joined on placement alone, so a bare `Root` in any package became norB | unresolved |
| Temporal-paper lookup | qNor clades mapped to norB (K045610). The norB reaction requires norC (K02305), which single-subunit qNor lacks; the qNor reaction is K045611 alone | qNor → norZ (K045611) |

The qNor mapping is a scientific decision recorded here for review.

`kolach_graftm_markers.tsv` has one row per gated protein and package:
`gene_id, package, gate_ko, gate_source (accepted|alternative), placement,
marker, feature, status (refined|excluded|unresolved|superseded|not_placed),
unresolved_reason`. GraftM's logs are kept in `kolach_graftm_markers.tsv.log`,
also when placement fails.
The assessment report counts each status per genome (rows, i.e. protein and
package pairs).

Packages: eight EMERGE packages from the temporal paper and the public GraftM
`7.60.mmoX_sMMO` package, distributed as one reproducible bundle
(`scripts/build_graftm_bundle.py`; SHA-256 pinned in `methods/graftm.py`).

## 6. CAZy substrates from dbCAN

Substrate definitions are DRAM2's current CAZy rules from
[dram-rules](https://github.com/BortonWrightonLabs/dram-rules) at
`3257b8604ab6e40c00e811d6ba0211b44dcf5648` (MIT licence):

- `rules_common.tsv`, the alias sheet every DRAM2 ecosystem sheet builds on;
- the ecosystem sheets that define CAZy substrates of their own: `rules_gut.tsv`
  (host glycans, β-glucans), `rules_aquatic.tsv` (marine algal polysaccharides)
  and `rules_eng_sys.tsv` (galactomannan).

These replace AnnoGuild's legacy `DRAM_CAZy_definitions.tsv`, which DRAM2 keeps
only as its opt-in `legacy` sheet (`rules.tsv`, family-only rules). Each rule
used is an OR list of family/EC pairs (the aquatic sheet omits the `EC:` prefix;
both spellings are accepted, as in DRAM2). A genome has a substrate when any
protein carries one of those pairs in its `dbcan_family_ec` column.

- Pairs come from one dbCAN-sub domain. DRAM2 instead pairs every family on a
  protein with every EC on it.
- Subfamilies are reduced to families (GH5_2 → GH5), as in Kolach's dbCAN parser.
- Otherwise matching is exact and case-insensitive, as in DRAM2. `3.2.1.-`
  matches only `3.2.1.-`; provisional ECs such as `2.4.1.n2` are accepted.

Only polymer substrates count toward the generalist (three or more) and
macromolecule-degrader labels. Subcategories of one polymer are merged so they
cannot count twice. **This grouping is provisional.**

| Product column | DRAM2 rules |
|---|---|
| CAZy-Cellulose | Cellulose |
| CAZy-Hemicellulose | Hemicellulose-Xylan, Hemicellulose-Other; Galactomannan (eng_sys) |
| CAZy-Pectin | Pectin |
| CAZy-Arabinogalactan | Arabinogalactan |
| CAZy-Cutin | Cutin |
| CAZy-Fructan | Fructan |
| CAZy-Starch_glycogen | StarchSpecific, StarchGlycogen |
| CAZy-Chitin | Chitin |
| CAZy-Beta_glucan | Beta-Glucan Other (gut); Laminarin (aquatic) |
| CAZy-Mucin | Mucin-O-glycan, Blood-group-glycan (gut) |
| CAZy-Glycosaminoglycans | Hyaluronan, Chondroitin-sulfate, Dermatan-sulfate, Keratan-sulfate, Heparin-heparan-sulfate, Mixed heparan/dermatan sulfate (gut) |
| CAZy-Host_N_glycan | Host-N-glycan (gut) |
| CAZy-Alginate | Alginate (aquatic) |
| CAZy-Fucoidan | Fucoidan (aquatic) |
| CAZy-Ulvan | Ulvan (aquatic) |
| CAZy-Red_algal_galactans | Agarose, Carrageenan, Porphyran, Funoran (aquatic) |

Not counted: `Microbially-derived` (peptidoglycan; it includes GH23/GH102–104
lytic transglycosylases that nearly every bacterium uses on its own cell wall,
so it would make almost every genome a macromolecule degrader),
`PlantPolymerMixed` (not substrate-specific), oligosaccharides,
disaccharides, β-glucosides and oligosaccharide oxidation; and, from the
ecosystem sheets, host glycosphingolipids, milk glycans and human milk
oligosaccharides, sialic-acid release, and the alginate/agarose rules DRAM2
classes as oligomers. They still appear in `kolach_cazy_substrates.tsv` as
`CAZy_other-*` rows. DRAM2 rules that mix KOs with family/EC pairs
(cellobiose, sucrose, trehalose, lactose, other disaccharides) and the
KO-defined polyphenol oxidase rule (`rules_ag.tsv`) are not evaluated.
AnnoGuild's generalist threshold was three of 19 legacy categories; current
DRAM2 has no rules for α-mannan or arabinose/fucose/rhamnose side-chain
cleavage, which existed only in the legacy sheet.

`kolach_cazy_substrates.tsv` lists every substrate per genome with the matched
pairs and genes, plus `called_signature_only`: the call using only pairs unique
to one substrate (over all DRAM2 family/EC rules, as AnnoGuild did over its
categories) and outside AnnoGuild's low-matching families (GH63, GH49, GH127,
CE2, GH23, PL30, PL8, PL33, GH88, GH67, GH98, CE4). The assessment report's
`specialisation_cazy_signature_only` gives the primary label under those
signature-only calls. Both are for comparison and never affect the guild labels.

## 7. Convert supported pathways to guild labels

Primary priority remains:

1. Methanogen: a supported methanogenesis route or the original KO heuristic,
   excluding a supported dissimilatory methanotrophy pathway.
2. Methanotroph: dissimilatory methanotrophy plus the original monooxygenase check.
3. Homoacetogen: Wood–Ljungdahl acetogen pathway.
4. Generalist: three CAZy substrate calls and three degradation calls.
5. Fermenter: two fermentation pathway calls.
6. Macromolecule degrader: any CAZy substrate call.
7. Monomer degrader: any degradation call.
8. Otherwise an empty primary cell.

The methanogen heuristic retains some Mcr/Hdr evidence plus four Fwd/Fmd KOs,
or RamA with a methyltransferase, or four acetoclastic-route KOs. Its original
monooxygenase exclusion is retained. These are historical metabolic-potential
heuristics, not a newly validated biological classifier.

```python
classify_specialisation(
    {"ethanol_fermentation-all": True, "lactate_fermentation-all": True},
    {"K00656", "K00132", "K00001", "K00016"},
)
# {'specialisation': 'fermenter',
#  'nitrogen_specialisation': 'None detected',
#  'sulfur_specialisation': ''}
```

Nitrogen priority remains comammox, ammonia oxidiser, denitrifier, nitrate
reducer, nitrite oxidiser, then nitrogen fixer. Sulfate reduction retains
priority over sulfur oxidation. All supported N/S roles appear separately
in the assessment report.

## 8. Outputs

| File | Contents |
|---|---|
| `kolach_product_refined.tsv` | Legacy Boolean matrix: genome, 55 pathways, 16 CAZy polymer columns |
| `kolach_specialisations.tsv` | Exactly genome, specialisation, nitrogen_specialisation, sulfur_specialisation |
| `kolach_metabolic_pathways.tsv` | Coverage, signatures, route, supporting/missing evidence and assessment |
| `kolach_specialisation_assessment.tsv` | Evidence sources, GraftM status counts, signature-only CAZy label, supported pathways, all N/S roles, heuristic flags |
| `kolach_cazy_substrates.tsv` | Every DRAM2 substrate per genome, with matched pairs and genes |
| `kolach_kegg_modules.tsv` | One row per genome and assessed module, with the call, coverage, required step count, and feature evidence |
| `kolach_kegg_module_matrix.tsv` | One Boolean column per assessed module, available with `--write-matrices` |
| `kolach_graftm_markers.tsv` (+ `.log`) | GraftM outcome per gated protein and package; GraftM logs |
| `kolach_specialisation_metadata.json` | Sources (AnnoGuild and dram-rules commits, GraftM bundle manifest), thresholds, policies and SHA-256 hashes of inputs and rules |

Booleans remain `True`/`False`. Missing primary and sulfur labels are empty;
missing nitrogen retains `None detected`. Legacy schemas are preserved; the
additional reports are separate files.

## 9. Bundled examples and legacy imports (Python API)

The synthetic profiles illustrate the rules; they are not reference genomes.
Their marker and CAZy inputs are supplied by hand. The Python API still allows
that for comparison with AnnoGuild; the CLI always computes both.

```python
from kolach.metabolism.specialise import specialise
specialise("examples/specialisation/annotations.tsv", "example_output",
           markers="examples/specialisation/markers.tsv",
           cazy_product="examples/specialisation/cazy_product.tsv")
```

| Genome | Primary | Nitrogen | Sulfur |
|---|---|---|---|
| EMPTY | Empty | None detected | Empty |
| FERMENTER | fermenter | None detected | Empty |
| GENERALIST | generalist | None detected | Empty |
| HOMOACETOGEN | homoacetogen | None detected | Empty |
| MACROMOLECULE | macromolecule_degrader | None detected | Empty |
| METHANOGEN | methanogen | None detected | Empty |
| METHANOTROPH | methanotroph | None detected | Empty |
| MONOMER | monomer_degrader | None detected | Empty |
| NITROGEN | Empty | comammox | Empty |
| SULFATE | Empty | None detected | sulfate_reducer |

The expected tables under `examples/specialisation/expected/` are checked
byte-for-byte. `product_table=` classifies an existing AnnoGuild product matrix
and `cazy_product=` imports AnnoGuild's verified CAZy columns; both exist for
parity checks. A `markers=` table needs `gene_id` and `feature` (`pmoA`,
`marker:pmoA` or `K109440`); with a `status` column only `refined` rows count.
Other options: `genome_column=` for a table with a genome column,
`ko_column="ko_id"` for legacy DRAM tables (comma/semicolon-separated KOs).

## Corrections and validation

[CHANGELOG.md](https://github.com/dylancronin/kolach/blob/main/CHANGELOG.md) records the classifier corrections (comma,
methylotrophic naming, methanotrophy exclusion, `ko_fdh` name, signature node
collisions, explicit Boolean parsing) and the GraftM corrections above. No
pathway thresholds or guild priorities changed; the KO-coverage denominator
and route policy were corrected (section 4).

```bash
PYTHONPATH=src python -m unittest discover -s tests -v
```

The pathway tests cover 27 profiles across 55 original pathways (1,485 Boolean
comparisons) captured from AnnoGuild; `scripts/verify_annoguild_parity.py`
re-checks them against a pinned AnnoGuild checkout with its real libraries.
The frozen AnnoGuild scorer reproduces all of them. Kolach's corrected coverage
changes 12 calls, all from called to not called, which the tests pin in
`CORRECTED_CALLS`.

The offline workflow test runs the real Snakemake DAG with stand-in `run_dbcan`
and `graftM` executables:

```bash
python -m unittest tests.test_metabolism.TestSpecialisationWorkflow -v
```

A captured KOfam call (K10944) on protein `001` in `001.faa` is placed as pmoA,
dbCAN evidence gives a starch substrate, and the genome is named `001` from the
FASTA. An unchanged rerun does nothing; `--genome-id 002` regenerates the reports.
GraftM gating, lookup, bundle reproducibility and archive safety are covered by
`tests/test_graftm.py`; CAZy matching by `tests/test_metabolism.py`.

Real-data checks are under `tests/annoguild_validation/` (see its README).
