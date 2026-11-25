"""Compare every scenario's outputs across the original, pandas and polars implementations.

    python tests/polars_migration_validation/parity.py [scenario ...]

Each scenario runs in a fresh process per implementation (PYTHONPATH set to
that implementation's source tree). Every written file must be byte-identical
between polars and pandas, and between polars and the original csv-module
code. The only normalisation is the checkout prefix inside specialisation
metadata, where bundled data files are recorded by absolute path; their
checksums are still compared. Results go to work/parity.json.
"""

import difflib
import json
import os
from pathlib import Path
import subprocess
import sys

from common import HERE, IMPLEMENTATIONS, PYTHON, WORK
from fixtures import prepare
from scenarios import SCENARIOS

REFERENCES = ("pandas", "original")  # each compared with polars


def run(source: Path, name: str, out: Path) -> subprocess.CompletedProcess:
    environment = {**os.environ, "PYTHONPATH": f"{source}{os.pathsep}{HERE}", "PYTHONHASHSEED": "0"}
    return subprocess.run([PYTHON, str(HERE / "scenarios.py"), name, str(out)], env=environment,
                          capture_output=True, text=True)


def normalised_bytes(path: Path, source: Path) -> bytes:
    data = path.read_bytes()
    if path.suffix == ".json":
        # Only the checkout that holds the bundled rule files differs.
        data = data.replace(str(source).encode(), b"<SRC>")
    return data


def files(directory: Path) -> set:
    return {path.relative_to(directory) for path in directory.rglob("*") if path.is_file()}


def difference(reference: tuple, candidate: tuple) -> dict:
    (ref, ref_src), (cand, cand_src) = reference, candidate
    ref_files, cand_files = files(ref), files(cand)
    report = {"files": len(ref_files), "only_reference": sorted(map(str, ref_files - cand_files)),
              "only_polars": sorted(map(str, cand_files - ref_files)), "different": {}}
    for relative in sorted(ref_files & cand_files):
        old, new = normalised_bytes(ref / relative, ref_src), normalised_bytes(cand / relative, cand_src)
        if old != new:
            diff = difflib.unified_diff(old.decode(errors="replace").splitlines(),
                                        new.decode(errors="replace").splitlines(), lineterm="", n=1)
            report["different"][str(relative)] = "\n".join(list(diff)[:40])
    report["status"] = "identical" if not (report["only_reference"] or report["only_polars"]
                                            or report["different"]) else "DIFFERENT"
    return report


def compare(name: str) -> dict:
    outputs = {}
    for label in ("polars", *REFERENCES):
        source = IMPLEMENTATIONS[label][0]
        out = WORK / "parity" / name / label
        process = run(source, name, out)
        if process.returncode:
            return {"status": "crashed", "implementation": label, "stderr": process.stderr[-4000:]}
        outputs[label] = (out, source)
    reports = {f"polars_vs_{label}": difference(outputs[label], outputs["polars"]) for label in REFERENCES}
    status = "identical" if all(report["status"] == "identical" for report in reports.values()) else "DIFFERENT"
    return {"status": status, **reports}


def main():
    prepare()
    names = sys.argv[1:] or list(SCENARIOS)
    reports = {name: compare(name) for name in names}
    for name, report in reports.items():
        counts = " ".join(f"{key}={value['status']}({value['files']} files)"
                          for key, value in report.items() if isinstance(value, dict))
        print(f"{name:24} {report['status']:10} {counts}")
        for key, value in report.items():
            if not isinstance(value, dict):
                continue
            for relative, diff in value.get("different", {}).items():
                print(f"  [{key}] {relative}\n{diff}")
            for side in ("only_reference", "only_polars"):
                if value.get(side):
                    print(f"  [{key}] {side}: {value[side][:10]}")
        if report["status"] == "crashed":
            print(report["implementation"], report["stderr"])
    path = WORK / "parity.json"
    previous = json.loads(path.read_text()) if path.is_file() else {}
    path.write_text(json.dumps({**previous, **reports}, indent=2) + "\n")
    sys.exit(0 if all(report["status"] == "identical" for report in reports.values()) else 1)


if __name__ == "__main__":
    main()
