# Output Schemas

This page documents the core tables produced under `annotations/` by `kolach annotate` (and `kolach integrate`). For the full directory layout and run manifest (`kolach_run.json`), see [Usage — Output layout](usage.md#output-layout). For dbCAN and specialisation tables under `metabolism/`, see [dbCAN / CAZy Annotation](dbcan.md) and [Metabolic Specialisation](specialisation.md).

## 1. Gene Summary Table (`annotations/kolach_annotations.tsv`)

In multi-genome runs, `gene_id` uses `<genome>__<gene>` and embedded `genome` and `source_gene_id` columns are included. When dbCAN runs, supplementary `dbcan_*` columns are appended (see [dbCAN / CAZy Annotation](dbcan.md)).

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
| `eggnog_pfams` | Supplementary Pfam domain annotations from eggNOG-mapper (`-` if absent). |
| `eggnog_cog_category` | Supplementary COG functional category from eggNOG-mapper (`-` if absent). |
| `eggnog_ec` | Supplementary EC number(s) from eggNOG-mapper (`-` if absent). |
| `eggnog_preferred_name` | Supplementary preferred gene name from eggNOG-mapper (`-` if absent). |

Values in multi-KO `KO:value` metric fields use six significant digits; unavailable values are written as `-`.

## 2. Per-Genome QC Summary (`annotations/kolach_genome_summary.tsv`)

Written at the end of every `kolach annotate` run with one row per genome:

| Column | Description |
| :--- | :--- |
| `genome` | Genome identifier. |
| `total_genes` | Total number of genes in the genome. |
| `annotated_genes` | Number of genes with a non-`-` `accepted_ko`. |
| `annotated_pct` | Percentage of genes annotated (`0.00`–`100.00`). |
| `unanimous`, `majority`, `single_tool`, `single_tool_with_candidate`, `dual_candidate`, `conflict`, `conflict_priority`, `unannotated` | Gene counts per `consensus_level`. |
| `dbcan_genes` | Genes with a dbCAN call (included when dbCAN ran). |
| `called_kegg_modules`, `called_emerge_pathways`, `called_cazy_substrates` | Counts of called modules, EMERGE pathways, and CAZy substrates (included when `--add-specialisations` ran). |
| *(metadata columns)* | Any extra columns joined from `-z/--metadata`. |

## 3. Evidence Table (`annotations/kolach_evidence.tsv`)

Each KO hit has a row for its gene and method. When dbCAN runs, its domain and similarity hits appear in separate rows with `ko = -`.

| Column | Description |
| :--- | :--- |
| `gene_id` | Protein identifier. |
| `ko` | Specific KEGG Orthology identifier. |
| `method` | Annotation method (`kofam`, `deepkoala`, `eggnog`, or `dbcan`). |
| `bit_score` | Full-sequence alignment bit score. |
| `e_value` | Full-sequence alignment E-value. |
| `domain_bit_score` | Domain bit score for HMM methods. |
| `domain_e_value` | Domain E-value for HMM methods. |
| `score_type` | Threshold score type (`full` or `domain` for KOfam, `probability` for DeepKOALA, `seed_hit` for eggNOG, `-` for dbCAN). |
| `bit_score_threshold` | Bit score cutoff for method (`0.75 * threshold` by default for rescued KOfam, profile cutoff for primary KOfam, min bitscore for eggNOG, `-` for DeepKOALA). |
| `e_value_threshold` | E-value cutoff for method (`1e-5` by default for rescued KOfam and eggNOG, `-` for primary KOfam and DeepKOALA). |
| `deepkoala_probability` | DeepKOALA prediction probability score. |
| `deepkoala_threshold` | DeepKOALA confidence threshold. |
| `eggnog_shared_seed_hit` | Boolean indicating whether eggNOG alignment metrics are shared across multiple candidate KOs (`True` for multi-KO eggNOG rows, `False` for other KO rows, `-` for dbCAN). |
| `original_status` | Pre-consensus status (`threshold_passing`, `heuristic_rescued`, `below_threshold`, `unknown`). |
| `cross_method_status` | Per-hit outcome (`accepted`, `heuristic_rescued`, `rescued`, `disambiguated_retained`, `disambiguated_dropped`, `alternative`, `conflict`, `unresolved_multi_ko`, `below_threshold_unrescued`, `unselected`, `supplementary`). `supplementary` marks dbCAN hits. `rescued` is a corroborated below-threshold KO retained as accepted or alternative; `heuristic_rescued` also labels KOfam rescues retained as alternatives; `unselected` covers other hits not retained in consensus. |
| `consensus_level` | Gene-level support pattern (`unanimous`, `majority`, `single_tool`, etc.); it does not by itself guarantee a unique `accepted_ko`. |
| `supporting_methods` | Other methods corroborating this specific KO. |

When dbCAN runs, the evidence table also includes these columns.

| Column | Description |
| :--- | :--- |
| `dbcan_method` | Source search (`hmm`, `dbCANsub`, or `diamond`). |
| `dbcan_feature_type` | `cazy_family`, `cazy_subfamily`, or `cazy_alignment`, respectively. |
| `dbcan_feature_id` | Identifier of the matching model or reference sequence. |
| `dbcan_query_start`, `dbcan_query_end` | Start and end of the match on the query protein. |
| `dbcan_coverage` | Model coverage when reported. |
| `dbcan_ec`, `dbcan_substrate` | EC and substrate annotations when available. |
| `dbcan_source_row` | Complete native result row encoded as JSON. |
