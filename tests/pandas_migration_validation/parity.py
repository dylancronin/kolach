"""Compare every scenario's outputs between the branch-point snapshot and the candidate.

    python tests/pandas_migration_validation/parity.py [scenario ...]

Each scenario runs in a fresh process per implementation (PYTHONPATH set to
baseline/src or the checkout's src). Every written file must be byte-identical.
The only normalisation is the checkout prefix inside specialisation metadata,
where bundled data files are recorded by absolute path; their checksums are
still compared. Results go to work/parity.json.
"""

import difflib
import json
import os
from pathlib import Path
import subprocess
import sys

from common import BASELINE_SRC, CANDIDATE_SRC, HERE, PYTHON, WORK
from fixtures import prepare
from scenarios import SCENARIOS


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


def compare(name: str) -> dict:
    outputs = {}
    for label, source in (("baseline", BASELINE_SRC), ("candidate", CANDIDATE_SRC)):
        out = WORK / "parity" / name / label
        process = run(source, name, out)
        if process.returncode:
            return {"status": "crashed", "implementation": label, "stderr": process.stderr[-4000:]}
        outputs[label] = (out, source)
    (base, base_src), (cand, cand_src) = outputs["baseline"], outputs["candidate"]
    base_files = {path.relative_to(base) for path in base.rglob("*") if path.is_file()}
    cand_files = {path.relative_to(cand) for path in cand.rglob("*") if path.is_file()}
    report = {"files": len(base_files), "only_baseline": sorted(map(str, base_files - cand_files)),
              "only_candidate": sorted(map(str, cand_files - base_files)), "different": {}}
    for relative in sorted(base_files & cand_files):
        old, new = normalised_bytes(base / relative, base_src), normalised_bytes(cand / relative, cand_src)
        if old != new:
            diff = difflib.unified_diff(old.decode(errors="replace").splitlines(),
                                        new.decode(errors="replace").splitlines(), lineterm="", n=1)
            report["different"][str(relative)] = "\n".join(list(diff)[:40])
    report["status"] = "identical" if not (report["only_baseline"] or report["only_candidate"]
                                            or report["different"]) else "DIFFERENT"
    return report


def main():
    prepare()
    names = sys.argv[1:] or list(SCENARIOS)
    reports = {name: compare(name) for name in names}
    for name, report in reports.items():
        print(f"{name:24} {report['status']:10} {report.get('files', '')} files")
        for relative, diff in report.get("different", {}).items():
            print(f"  {relative}\n{diff}")
        for key in ("only_baseline", "only_candidate"):
            if report.get(key):
                print(f"  {key}: {report[key][:10]}")
        if report["status"] == "crashed":
            print(report["stderr"])
    path = WORK / "parity.json"
    previous = json.loads(path.read_text()) if path.is_file() else {}
    path.write_text(json.dumps({**previous, **reports}, indent=2) + "\n")
    sys.exit(0 if all(report["status"] == "identical" for report in reports.values()) else 1)


if __name__ == "__main__":
    main()
