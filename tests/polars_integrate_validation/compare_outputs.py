"""Run every case under the reference and the rewrite and compare their outputs cell by cell.

    python compare_outputs.py [case ...]

Reference: integrate.py as on feature/polars-table-pipeline (f27c210, its
source archived in reference/src). Candidate: this checkout's src.

Files must have the same header, row width, order, quoting and line endings, and errors the same
type and message. A differing cell is allowed only as one of:

- `evalue_digits`: both texts are adjacent floats of the same sign in an E-value
  column and the rewrite uses its usual numeric formatting;
- `integer_text`: the same number written as an integer by the reference and
  as a float by the rewrite (pandas kept all-integer columns as integers).

KO-qualified lists ('K00001:1.5e-61,K00002:-') are compared item by item.
Every other difference is reported as `other` and fails the run.
Results go to work/compare.json.
"""

from collections import Counter
import csv
import io
from itertools import zip_longest
import json
import math
from concurrent.futures import ThreadPoolExecutor
import os
from pathlib import Path
import subprocess
import sys

from cases import CUTOFF_TIE, EXPECTED_ERRORS, HERE, cases, prepare

PYTHON = os.environ.get("KOLACH_PYTHON", "/fs/ess/PDS0325/bioinformatic_tools/miniforge3/envs/kolach/bin/python")
IMPLEMENTATIONS = {"reference": HERE / "reference" / "src", "rewrite": HERE.parents[1] / "src"}
WORK = HERE / "work" / "compare"


def run(implementation: str, name: str) -> Path:
    out = WORK / name / implementation
    environment = {**os.environ, "PYTHONPATH": str(IMPLEMENTATIONS[implementation]), "PYTHONHASHSEED": "0",
                   "PYTHONUSERBASE": str(HERE.parent / "polars_migration_validation" / "userbase")}
    process = subprocess.run([PYTHON, str(HERE / "cases.py"), name, str(out)], env=environment,
                             capture_output=True, text=True)
    if process.returncode:
        raise RuntimeError(f"{implementation} {name} crashed:\n{process.stderr[-3000:]}")
    return out


def _number(text: str):
    try:
        value = float(text)
    except ValueError:
        return None
    return value if math.isfinite(value) else None


EVALUE_COLUMNS = {"kofam_evalue", "eggnog_evalue", "e_value", "domain_e_value"}
METRICS = EVALUE_COLUMNS | {
    "kofam_threshold", "kofam_bit_score", "eggnog_bit_score", "deepkoala_score", "deepkoala_threshold",
    "bit_score", "domain_bit_score", "bit_score_threshold", "e_value_threshold", "deepkoala_probability",
}


def classify(column: str, old: str, new: str) -> str:
    """Classify a changed metric without allowing numerical changes to identifiers or other text."""
    if old == new:
        return "same"
    if column not in METRICS:
        return "other"
    if ":" in old or ":" in new:
        old_items, new_items = old.split(","), new.split(",")
        if len(old_items) != len(new_items):
            return "other"
        kinds = set()
        for old_item, new_item in zip(old_items, new_items):
            old_ko, old_colon, old_value = old_item.partition(":")
            new_ko, new_colon, new_value = new_item.partition(":")
            if old_ko != new_ko or not (old_colon and new_colon):
                return "other"
            kinds.add(classify(column, old_value, new_value))
        return next((kind for kind in ("other", "evalue_digits", "integer_text") if kind in kinds), "other")
    a, b = _number(old), _number(new)
    if a is None or b is None:
        return "other"
    if old.lstrip("+-").isdigit() and (new == old + ".0" or (int(old) == b and new == repr(b))):
        return "integer_text"
    if (column in EVALUE_COLUMNS and a != b and math.nextafter(a, b) == b
            and math.copysign(1.0, a) == math.copysign(1.0, b) and new in (repr(b), f"{b:.6g}")):
        return "evalue_digits"
    return "other"


def _tsv_records(handle):
    """Keep each parsed record together with its exact quoting and line endings."""
    lines = []

    def record_lines():
        for line in handle:
            lines.append(line)
            yield line

    for cells in csv.reader(record_lines(), delimiter="\t"):
        yield cells, "".join(lines)
        lines.clear()


def _tsv_text(cells) -> str:
    buffer = io.StringIO(newline="")
    # Both production writers quote embedded CR and LF, then end each TSV row with LF.
    csv.writer(buffer, delimiter="\t", lineterminator="\r\n").writerow(cells)
    return buffer.getvalue()[:-2] + "\n"


def compare_tables(old_path: Path, new_path: Path, expected_tie=None) -> dict:
    report = {"rows": 0, "cells": Counter(), "examples": {}}
    with old_path.open(newline="", encoding="utf-8") as old_file, new_path.open(newline="", encoding="utf-8") as new_file:
        old_rows = _tsv_records(old_file)
        new_rows = _tsv_records(new_file)
        old_header = next(old_rows, None)
        new_header = next(new_rows, None)
        if not old_header or old_header != new_header:
            report["cells"]["other"] += 1
            report["examples"]["header"] = [old_header, new_header]
            return report
        header = old_header[0]
        if expected_tie and not expected_tie.keys() <= set(header):
            report["cells"]["other"] += 1
            return report
        for row_num, (old_record, new_record) in enumerate(zip_longest(old_rows, new_rows), start=2):
            report["rows"] += 1
            if old_record is None or new_record is None:
                report["cells"]["other"] += 1
                report["examples"].setdefault("missing_row", row_num)
                continue
            old, old_text = old_record
            new, new_text = new_record
            if len(old) != len(header) or len(new) != len(header):
                report["cells"]["other"] += 1
                report["examples"].setdefault("width", [row_num, old, new])
                continue
            if old_text != new_text and (old_text != _tsv_text(old) or new_text != _tsv_text(new)):
                report["cells"]["other"] += 1
                report["examples"].setdefault("quoting_or_line_ending", row_num)
            for column, old_cell, new_cell in zip(header, old, new):
                kind = classify(column, old_cell, new_cell)
                if expected_tie and column in expected_tie:
                    if old[0] != "g1" or (old_cell, new_cell) != expected_tie[column]:
                        kind = "other"
                    elif column not in EVALUE_COLUMNS:
                        kind = "cutoff_tie"
                report["cells"][kind] += 1
                if kind != "same":
                    report["cells"][f"{kind}:{column}"] += 1
                    examples = report["examples"].setdefault(kind, [])
                    if len(examples) < 5:
                        examples.append([new[0], column, old_cell, new_cell])
    if expected_tie and report["rows"] != 1:
        report["cells"]["other"] += 1
    return report


def compare(name: str) -> dict:
    reference, rewrite = run("reference", name), run("rewrite", name)
    errors = [(path / "error.json").read_text() if (path / "error.json").exists() else None
              for path in (reference, rewrite)]
    if name in EXPECTED_ERRORS or any(errors):
        matching = name in EXPECTED_ERRORS and errors[0] is not None and errors[0] == errors[1]
        return {"status": "identical" if matching else "DIFFERENT", "errors": errors}
    tie = CUTOFF_TIE if name == "evalue_cutoff_tie" else {}
    tables = {table: compare_tables(reference / table, rewrite / table, tie.get(table))
              for table in ("kolach_annotations.tsv", "kolach_evidence.tsv")}
    other = sum(report["cells"]["other"] for report in tables.values())
    allowed = sum(report["cells"]["evalue_digits"] + report["cells"]["integer_text"] for report in tables.values())
    status = "DIFFERENT" if other else ("intended" if tie else "allowed" if allowed else "identical")
    return {"status": status, "tables": tables}


def main():
    prepare()
    names = sys.argv[1:] or list(cases())
    with ThreadPoolExecutor(max_workers=int(os.environ.get("WORKERS", "4"))) as pool:
        reports = dict(zip(names, pool.map(compare, names)))
    totals = Counter()
    for name, report in reports.items():
        totals[report["status"]] += 1
        cells = Counter()
        for table in report.get("tables", {}).values():
            cells.update({key: value for key, value in table["cells"].items() if key != "same"})
        print(f"{name:52} {report['status']:10} {dict(cells) if cells else ''}")
        if report["status"] in ("DIFFERENT", "intended"):
            print(json.dumps(report, indent=1, default=str)[:3000])
    print(dict(totals))
    WORK.mkdir(parents=True, exist_ok=True)
    (WORK.parent / "compare.json").write_text(json.dumps(reports, indent=1, default=str) + "\n")
    sys.exit(1 if totals["DIFFERENT"] else 0)


if __name__ == "__main__":
    main()
