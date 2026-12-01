# Pathway viewer vs anvi'o `anvi-draw-kegg-pathways`

**Question:** does `kolach_pathways.html` colour exactly the KEGG map boxes that anvi'o colours for the same KO calls?

**Answer:** yes. Over 269 maps and 28,242 KO entries, the viewer and anvi'o agree on every entry, with 0 mismatches.

## Setup

- **Genome:** the anvi'o validation genome (`tests/anvio_validation/`, 3,096 genes with anvi'o gene caller IDs). Calls come from kolach's final integration of that genome (`preservation_output/`): 1,922 genes with an `accepted_ko` and 3,013 gene/KO pairs in `accepted_ko` plus `alternative_kos`.
- **Same maps:** `prepare.py` builds `db/kegg_maps.json` with `download_kegg_maps(kgml_dir=...)` from the KGML bundled with anvi'o-9 (`anvio/data/misc/KEGG/map_images/kgml/1x/ko`), so both tools draw from the same snapshot. It holds 497 maps: 486 standard, 8 overview and 3 global. Seven ko00001 maps have no KO KGML.
- **anvi'o:** `run_anvio.sh` (Slurm job 58034383, 2 CPUs, about 5 min) copies `contigs.db` twice and imports kolach's calls as the only `KOfam` source of each copy: (A) `accepted_ko` and (B) `accepted_ko` plus `alternative_kos`. It then runs the real `anvi-draw-kegg-pathways --ko` CLI through `draw_anvio.py`. That script wraps `Mapper._draw_map` to record each ortholog entry's fill (boxes) or stroke (lines) just before anvi'o draws the PDF, so anvi'o's own logic decides what is coloured. anvi'o drew 249 maps for A and 269 for B.
- **kolach:** `audit.sh` opens the report in headless Chrome with `#audit=1`. The page draws every embedded map and records the paint of each KO entry, so the check covers what the viewer actually draws, not a Python recomputation.
- **Comparison:** `compare.py` expects:
  - coloured in A ⇔ kolach accepted;
  - coloured in B ⇔ kolach accepted or alternative-only.

  It also checks that the maps drawn match (A = maps with an accepted call, B = maps kolach embeds) and that every entry's KO list in anvi'o's KGML equals kolach's cache. anvi'o uses its 2x KGML for standard and overview maps and 1x for global maps; kolach uses 1x.

## Result (`output/comparison.json`)

| | count |
|---|---:|
| Maps drawn by kolach / anvi'o (A) / anvi'o (B) | 269 / 249 / 269 |
| KO entries compared | 28,242 |
| accepted (coloured in A and B) | 3,246 |
| alternative-only (coloured only in B) | 645 |
| not called (coloured in neither) | 24,351 |
| entries whose KO lists were compared | 28,242 |
| **mismatches** | **0** |

`side_by_side.py` writes `output/side_by_side.html`, which puts anvi'o's drawings (A, B) next to the kolach viewer (labels set to KO, `&bare=1`) for ko00010, ko00020, ko00190, ko00680, ko00910, ko00250, ko02020 and ko01200. Every orange kolach box is green only in anvi'o's B drawing. For example, in ko00010 these are K01905, K13951/K22473 and K00114.

`output/` holds the PDFs, PNGs and databases and is not committed: anvi'o draws on KEGG's map images.

## Reproduce

```bash
source /fs/ess/PDS0325/bioinformatic_tools/miniforge3/bin/activate kolach
export PYTHONUSERBASE=$PWD/../polars_migration_validation/userbase PYTHONPATH=$PWD/../../src
python prepare.py              # kegg_maps.json, kolach_pathways.html, function tables
mkdir -p logs && sbatch run_anvio.sh
bash audit.sh                  # after the job: what the viewer draws
python compare.py              # exit 0 when every entry agrees
python side_by_side.py
```
