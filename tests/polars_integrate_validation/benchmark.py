"""Timing and peak memory of integrate_annotations: reference (pandas, f27c210) vs rewrite (polars).

    python benchmark.py [--repeats 5] [--scales 1 4 10]

Inputs are the SynComm tool tables (29,327 genes), plus copies scaled by
repeating every gene under a new ID (`<gene>_copyN`). Each sample is a fresh
process; implementations alternate and the first of each pair alternates
between repeats. The timer covers reading, deciding, summarising and writing
both tables; imports are measured separately. Peak memory is the worker's
VmHWM. Both implementations' outputs are compared with compare_outputs.classify
before timings are reported. Results go to work/benchmark.json.
"""

import argparse
import gc
import json
import os
from pathlib import Path
import platform
import statistics
import subprocess
import sys
import time

START = time.perf_counter()
HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))

from cases import OUT, SYNCOMM, integration_entrypoint  # noqa: E402
from compare_outputs import IMPLEMENTATIONS, PYTHON, compare_tables  # noqa: E402

WORK = HERE / "work"
KEGG_DB = Path("/fs/scratch/PDS0325/Cronin/kolach-db")
TOOLS = {"kofam": "kofam_annotations.tsv", "deepkoala": "deepkoala_annotations.tsv",
         "eggnog": "eggnog_annotations.tsv"}


def scaled_inputs(scale: int) -> dict:
    """The SynComm inputs repeated `scale` times with renamed genes (written once, reused)."""
    if scale == 1:
        return {"protein_fasta": SYNCOMM / "proteins.faa", **{f"{tool}_tsv": OUT / name for tool, name in TOOLS.items()}}
    directory = WORK / "inputs" / f"scale_{scale}"
    paths = {"protein_fasta": directory / "proteins.faa", **{f"{tool}_tsv": directory / name
                                                            for tool, name in TOOLS.items()}}
    if all(path.is_file() for path in paths.values()):
        return paths
    directory.mkdir(parents=True, exist_ok=True)
    with open(SYNCOMM / "proteins.faa") as source, open(paths["protein_fasta"], "w") as target:
        lines = source.read().splitlines(keepends=True)
        for copy in range(scale):
            for line in lines:
                if line.startswith(">"):
                    gene, space, rest = line[1:].partition(" ")
                    line = f">{gene.rstrip()}_copy{copy}{space}{rest}" if space else f">{gene.rstrip()}_copy{copy}\n"
                target.write(line)
    for tool, name in TOOLS.items():
        with open(OUT / name, newline="") as source:
            lines = source.read().splitlines(keepends=True)
        # eggNOG keeps its comment lines once; data lines are repeated with renamed genes.
        header_end = next(index for index, line in enumerate(lines) if not line.startswith("##")) + 1
        head, body = lines[:header_end], lines[header_end:]
        with open(paths[f"{tool}_tsv"], "w", newline="") as target:
            target.writelines(head)
            for copy in range(scale):
                for line in body:
                    if line.startswith("#") or not line.strip():
                        if copy == 0:
                            target.write(line)
                        continue
                    gene, tab, rest = line.partition("\t")
                    target.write(f"{gene}_copy{copy}{tab}{rest}")
    return paths


def worker(scale: int, out: Path) -> dict:
    integrate_annotations = integration_entrypoint()

    import_seconds = time.perf_counter() - START
    inputs = scaled_inputs(scale)
    for path in inputs.values():
        with open(path, "rb") as handle:
            while handle.read(1 << 20):
                pass
    gc.collect()
    start = time.perf_counter()
    integrate_annotations(output_tsv=out / "kolach_annotations.tsv", database_dir=KEGG_DB, **inputs)
    seconds = time.perf_counter() - start
    peak = next(int(line.split()[1]) / 1024 for line in Path("/proc/self/status").read_text().splitlines()
                if line.startswith("VmHWM:"))
    return {"seconds": seconds, "import_seconds": import_seconds, "peak_mib": peak}


def measure(implementation: str, scale: int) -> dict:
    out = WORK / "benchmark" / f"scale_{scale}" / implementation
    out.mkdir(parents=True, exist_ok=True)
    environment = {**os.environ, "PYTHONPATH": str(IMPLEMENTATIONS[implementation]), "PYTHONHASHSEED": "0",
                   "PYTHONUSERBASE": str(HERE.parent / "polars_migration_validation" / "userbase")}
    process = subprocess.run([PYTHON, str(Path(__file__)), "--worker", str(scale), str(out)], env=environment,
                             capture_output=True, text=True)
    if process.returncode:
        raise RuntimeError(f"{implementation} scale {scale} failed:\n{process.stderr[-3000:]}")
    return json.loads(process.stdout.strip().splitlines()[-1])


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--repeats", type=int, default=5)
    parser.add_argument("--scales", type=int, nargs="*", default=[1, 4, 10])
    parser.add_argument("--worker", nargs=2)
    args = parser.parse_args()
    if args.worker:
        print(json.dumps(worker(int(args.worker[0]), Path(args.worker[1]))))
        return
    import polars

    report = {"environment": {"python": platform.python_version(), "polars": polars.__version__,
                              "host": platform.node(), "slurm_job": os.environ.get("SLURM_JOB_ID"),
                              "cpus": os.environ.get("SLURM_CPUS_PER_TASK")}, "scales": {}}
    for scale in args.scales:
        scaled_inputs(scale)
        samples = {"reference": [], "rewrite": []}
        for repeat in range(args.repeats):
            order = ("reference", "rewrite") if repeat % 2 == 0 else ("rewrite", "reference")
            for implementation in order:
                samples[implementation].append(measure(implementation, scale))
        base = WORK / "benchmark" / f"scale_{scale}"
        parity = {name: {key: dict(value) if key == "cells" else value for key, value in
                         compare_tables(base / "reference" / name, base / "rewrite" / name).items()
                         if key != "examples"}
                  for name in ("kolach_annotations.tsv", "kolach_evidence.tsv")}
        other = sum(table["cells"].get("other", 0) for table in parity.values())
        medians = {impl: {key: statistics.median(sample[key] for sample in values)
                          for key in ("seconds", "import_seconds", "peak_mib")} for impl, values in samples.items()}
        genes = sum(1 for line in open(scaled_inputs(scale)["protein_fasta"]) if line.startswith(">"))
        report["scales"][str(scale)] = {"genes": genes, "parity_other_cells": other, "parity": parity,
                                        "samples": samples, "medians": medians}
        print(f"scale {scale:>2} ({genes:>7} genes) other-diff cells={other}  "
              f"reference {medians['reference']['seconds']:.2f}s/{medians['reference']['peak_mib']:.0f}MiB  "
              f"rewrite {medians['rewrite']['seconds']:.2f}s/{medians['rewrite']['peak_mib']:.0f}MiB  "
              f"({medians['rewrite']['seconds'] / medians['reference']['seconds'] - 1:+.1%} time, "
              f"{medians['rewrite']['peak_mib'] / medians['reference']['peak_mib'] - 1:+.1%} memory)", flush=True)
        (WORK / "benchmark.json").write_text(json.dumps(report, indent=1) + "\n")
        if other:
            raise SystemExit(f"Scale {scale} had {other} unexpected differences")


if __name__ == "__main__":
    main()
