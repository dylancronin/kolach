"""Prepare the kolach side of the pathway-viewer validation against anvi'o.

Run in the kolach environment from the repository root (see run.sh):

1. Build `db/kegg_maps.json` from the KGML files bundled with anvi'o-9, so both
   tools draw from identical map geometry and KO lists.
2. Write `kolach_pathways.html` for the anvi'o validation genome's kolach run.
   That run has no specialisation step, so `run/` holds its annotation and
   evidence tables plus KEGG module completeness scored by kolach's own module
   code (`evaluate_kegg_modules`), so the viewer's module panel is exercised too.
3. Write two anvi'o function-import tables of kolach's calls, keyed by the same
   anvi'o gene caller IDs: `functions_accepted.tsv` (accepted_ko) and
   `functions_accepted_alternative.tsv` (accepted_ko plus alternative_kos).
"""

import argparse
import csv
from pathlib import Path
import re
import shutil

from kolach.kegg.maps import download_kegg_maps
from kolach.metabolism.modules import evaluate_kegg_modules, load_kegg_modules, write_module_reports
from kolach.report.viewer import build_report

HERE = Path(__file__).resolve().parent
REPO = HERE.parents[1]
ANVIO_KEGG = Path("/fs/ess/PDS0325/bioinformatic_tools/miniforge3/envs/anvio-9/lib/python3.10/"
                  "site-packages/anvio/data/misc/KEGG")
KO = re.compile(r"K\d{5}")
GENOME = "anvio_validation_genome"


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--annotation-dir", default=REPO / "tests/anvio_validation/preservation_output",
                        type=Path, help="kolach output for the anvi'o validation genome")
    parser.add_argument("--kegg-dir", default=ANVIO_KEGG, type=Path, help="anvi'o KEGG data directory")
    args = parser.parse_args()

    db = HERE / "db"
    db.mkdir(exist_ok=True)
    # The KEGG hierarchy and module definitions used by the multi-genome validation run.
    for name in ("ko00001.json", "kegg_modules.json"):
        if not (db / name).is_file():
            shutil.copy2(REPO / "tests/multi_genome_validation/db" / name, db / name)
    download_kegg_maps(db, kgml_dir=args.kegg_dir / "map_images/kgml/1x/ko")

    output = HERE / "output"
    run = output / "run"
    run.mkdir(parents=True, exist_ok=True)
    for name in ("kolach_annotations.tsv", "kolach_evidence.tsv"):
        shutil.copy2(args.annotation_dir / name, run / name)
    with open(run / "kolach_annotations.tsv", encoding="utf-8", newline="") as handle:
        kos = {ko for row in csv.DictReader(handle, delimiter="\t") for ko in KO.findall(row["accepted_ko"])}
    modules, _ = load_kegg_modules(db / "kegg_modules.json")
    write_module_reports(run, evaluate_kegg_modules(modules, {GENOME: kos}), [GENOME], False)
    report = build_report(run, db, output / "kolach_pathways.html", genome_id=GENOME)
    print(f"[validation] wrote {report}")

    rows_a, rows_b = [], []
    with open(args.annotation_dir / "kolach_annotations.tsv", encoding="utf-8", newline="") as handle:
        for row in csv.DictReader(handle, delimiter="\t"):
            accepted = KO.findall(row["accepted_ko"])
            alternatives = [ko for ko in KO.findall(row["alternative_kos"]) if ko not in accepted]
            for ko in accepted:
                rows_a.append((row["gene_id"], ko, row["definition"]))
            rows_b.extend((row["gene_id"], ko, "kolach") for ko in accepted + alternatives)
    for name, rows in (("functions_accepted.tsv", rows_a), ("functions_accepted_alternative.tsv", rows_b)):
        with open(output / name, "w", encoding="utf-8", newline="") as handle:
            writer = csv.writer(handle, delimiter="\t", lineterminator="\n")
            writer.writerow(["gene_callers_id", "source", "accession", "function", "e_value"])
            for gene, ko, function in rows:
                writer.writerow([gene, "KOfam", ko, function if function not in ("", "-") else ko, "0"])
        print(f"[validation] wrote {output / name} ({len(rows)} gene/KO rows)")


if __name__ == "__main__":
    main()
