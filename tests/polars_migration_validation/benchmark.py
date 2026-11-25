"""Timing and peak memory of the original, pandas and polars table pipelines.

    python tests/polars_migration_validation/benchmark.py [--repeats 3] [--tasks ...] [--implementations ...]

Every measurement is a fresh process with PYTHONPATH set to one
implementation (see common.IMPLEMENTATIONS); implementations are measured in a
rotating order, so each goes first equally often across repeats. Inputs are read once before timing to warm the
filesystem cache. Each worker reports:

- import_seconds: importing Kolach's modules (startup cost, outside the timers);
- seconds: the timed operation, which includes structural validation,
  conversion, processing and writing as noted per task;
- peak_mib: the worker's VmHWM (imports included);
- sha256 of what the task wrote or returned, so parity is checked before timings are read.

Results (individual samples and medians) go to work/benchmark.json.
"""

import argparse
import gc
import hashlib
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

from common import IMPLEMENTATIONS, KEGG_DB, PYTHON, SYNCOMM, SYNCOMM_OUT, WORK, peak_memory_mib  # noqa: E402

TASKS = {
    # task: (description, datasets)
    "ko_features": ("read_genome_features(features=('ko',)): read, validate, aggregate, return dictionaries",
                    ("syncomm", "100000", "1000000")),
    "compare_ko": ("compare_groups(features=('ko',)): the complete comparison, including statistics and writing",
                   ("syncomm", "100000", "1000000")),
    "compare_all": ("compare_groups with ko, pathway, cazy and specialisation features", ("syncomm", "100000")),
    "integrate": ("integrate_annotations for the three SynComm tools, including writing both tables",
                  ("syncomm",)),
    "integrate_export": ("export_tables alone, on the SynComm integration result", ("syncomm",)),
    "specialise": ("specialise with GraftM markers and dbCAN CAZy evidence (SynComm)", ("syncomm",)),
    "pathways": ("annotate_pathways on the SynComm annotations", ("syncomm",)),
}


def digest_file(path: Path) -> str:
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def digest_tree(directory: Path) -> str:
    digest = hashlib.sha256()
    for path in sorted(Path(directory).rglob("*.tsv")):
        digest.update(path.name.encode())
        digest.update(path.read_bytes())
    return digest.hexdigest()


def warm(path):
    with open(path, "rb") as handle:
        while handle.read(1 << 20):
            pass


def worker(task: str, dataset: str, out: Path) -> dict:
    from kolach import compare, integrate, pathways  # noqa: F401
    from kolach.metabolism import specialise

    import_seconds = time.perf_counter() - START
    fixtures = json.loads((WORK / "fixtures.json").read_text())
    data = fixtures["datasets"].get(dataset, {})
    out.mkdir(parents=True, exist_ok=True)
    for path in (data.get("annotations"), data.get("groups"), data.get("metabolic_pathways")):
        if path:
            warm(path)
    gc.collect()
    if task == "ko_features":
        start = time.perf_counter()
        value = compare.read_genome_features(data["annotations"], features=("ko",))
        seconds = time.perf_counter() - start
        fingerprint = hashlib.sha256(json.dumps(value, sort_keys=True).encode()).hexdigest()
    elif task in ("compare_ko", "compare_all"):
        features = ("ko",) if task == "compare_ko" else ("ko", "pathway", "cazy", "specialisation")
        start = time.perf_counter()
        compare.compare_groups(data["annotations"], data["groups"], out, features=features, database_dir=KEGG_DB,
                               metabolic_pathways=data["metabolic_pathways"], verbose=False)
        seconds = time.perf_counter() - start
        fingerprint = digest_tree(out)
    elif task in ("integrate", "integrate_export"):
        inputs = dict(protein_fasta=SYNCOMM / "proteins.faa", kofam_tsv=SYNCOMM_OUT / "kofam_annotations.tsv",
                      deepkoala_tsv=SYNCOMM_OUT / "deepkoala_annotations.tsv",
                      eggnog_tsv=SYNCOMM_OUT / "eggnog_annotations.tsv")
        for path in inputs.values():
            warm(path)
        if task == "integrate":
            start = time.perf_counter()
            integrate.integrate_annotations(output_tsv=out / "kolach_annotations.tsv", **inputs)
            seconds = time.perf_counter() - start
        else:
            result = integrate.integrate_annotations(**inputs)
            gc.collect()
            start = time.perf_counter()
            integrate.export_tables(result, result.attrs["evidence"], out / "kolach_annotations.tsv")
            seconds = time.perf_counter() - start
        fingerprint = digest_tree(out)
    elif task == "specialise":
        start = time.perf_counter()
        specialise.specialise(SYNCOMM_OUT / "kolach_annotations.tsv", out,
                              gene_genome_map=SYNCOMM / "gene_genome_map.tsv",
                              markers=SYNCOMM_OUT / "kolach_graftm_markers.tsv", cazy_from_dbcan=True)
        seconds = time.perf_counter() - start
        fingerprint = digest_tree(out)
    elif task == "pathways":
        start = time.perf_counter()
        pathways.annotate_pathways(SYNCOMM_OUT / "kolach_annotations.tsv", out / "pathways.tsv", KEGG_DB,
                                   verbose=False)
        seconds = time.perf_counter() - start
        fingerprint = digest_file(out / "pathways.tsv")
    else:
        raise ValueError(task)
    return {"seconds": seconds, "import_seconds": import_seconds, "peak_mib": peak_memory_mib(),
            **resident_split_mib(), "sha256": fingerprint}


def resident_split_mib() -> dict:
    """Resident memory at the end of the task, split into anonymous memory and file-backed pages.

    polars memory-maps its input, so file pages it read count towards VmHWM;
    they are reclaimable page cache, unlike anonymous memory.
    """
    fields = {}
    for line in Path("/proc/self/status").read_text().splitlines():
        key, _, value = line.partition(":")
        if key in ("RssAnon", "RssFile"):
            fields[f"{key.lower()}_mib"] = int(value.split()[0]) / 1024
    return fields


def measure(implementation: str, task: str, dataset: str) -> dict:
    source, extra = IMPLEMENTATIONS[implementation]
    out = WORK / "benchmark" / f"{task}_{dataset}_{implementation}"
    environment = {**os.environ, "PYTHONPATH": str(source), "PYTHONHASHSEED": "0", **extra}
    start = time.perf_counter()
    process = subprocess.run([PYTHON, str(Path(__file__)), "--worker", task, dataset, str(out)],
                             env=environment, capture_output=True, text=True)
    if process.returncode:
        raise RuntimeError(f"{implementation} {task} {dataset} failed:\n{process.stderr[-3000:]}")
    return {**json.loads(process.stdout.strip().splitlines()[-1]), "process_seconds": time.perf_counter() - start}


def git_commit(path) -> str:
    try:
        return subprocess.run(["git", "-C", str(path), "rev-parse", "HEAD"], capture_output=True, text=True,
                              check=True).stdout.strip()
    except (OSError, subprocess.CalledProcessError):
        return "unknown"


def environment_report() -> dict:
    import numpy
    import pandas
    import polars

    polars_src = IMPLEMENTATIONS["polars"][0]
    return {
        "python": platform.python_version(), "pandas": pandas.__version__, "polars": polars.__version__,
        "numpy": numpy.__version__, "polars_threads": polars.thread_pool_size(),
        "original_commit": (IMPLEMENTATIONS["original"][0].parent / "COMMIT").read_text().strip(),
        "pandas_commit": (IMPLEMENTATIONS["pandas"][0].parent / "COMMIT").read_text().strip(),
        "polars_commit": git_commit(polars_src), "polars_has_uncommitted_changes": bool(subprocess.run(
            ["git", "-C", str(polars_src.parent), "status", "--porcelain", "src"], capture_output=True,
            text=True).stdout),
        "host": platform.node(), "slurm_job": os.environ.get("SLURM_JOB_ID"),
        "cpus": os.environ.get("SLURM_CPUS_PER_TASK"), "memory_mb": os.environ.get("SLURM_MEM_PER_NODE"),
        "cache": "each input file read once in the worker before timing (warm filesystem cache)",
    }


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--repeats", type=int, default=3)
    parser.add_argument("--tasks", nargs="*", default=list(TASKS))
    parser.add_argument("--implementations", nargs="*", default=list(IMPLEMENTATIONS))
    parser.add_argument("--worker", nargs=3, metavar=("TASK", "DATASET", "OUT"))
    args = parser.parse_args()
    if args.worker:
        task, dataset, out = args.worker
        print(json.dumps(worker(task, dataset, Path(out))))
        return

    from fixtures import prepare

    fixtures = prepare()
    path = WORK / "benchmark.json"
    # Tasks measured by an earlier run on this checkout are kept unless measured again.
    previous = json.loads(path.read_text())["tasks"] if path.is_file() else {}
    report = {"environment": environment_report(), "fixtures": fixtures, "tasks": previous}
    for task in args.tasks:
        description, datasets = TASKS[task]
        for dataset in datasets:
            implementations = list(args.implementations)
            samples = {implementation: [] for implementation in implementations}
            for repeat in range(args.repeats):
                shift = repeat % len(implementations)
                for implementation in implementations[shift:] + implementations[:shift]:
                    samples[implementation].append(measure(implementation, task, dataset))
            hashes = {sample["sha256"] for values in samples.values() for sample in values}
            medians = {impl: {key: statistics.median(sample[key] for sample in values)
                              for key in ("seconds", "import_seconds", "peak_mib", "rssanon_mib", "rssfile_mib",
                                          "process_seconds")}
                       for impl, values in samples.items()}
            changes = {f"{impl}_vs_{reference}": {
                "runtime": medians[impl]["seconds"] / medians[reference]["seconds"] - 1,
                "peak_memory": medians[impl]["peak_mib"] / medians[reference]["peak_mib"] - 1}
                for impl in ("polars", "polars-1thread") for reference in ("pandas", "original")
                if impl in medians and reference in medians}
            entry = {
                "description": description, "rows": fixtures["datasets"][dataset]["rows"],
                "parity": len(hashes) == 1, "samples": samples, "medians": medians, "changes": changes,
            }
            report["tasks"][f"{task}/{dataset}"] = entry
            timings = "  ".join(f"{impl} {medians[impl]['seconds']:.3f}s/{medians[impl]['peak_mib']:.0f}MiB"
                                for impl in implementations)
            print(f"{task:18} {dataset:>8} parity={entry['parity']}  {timings}", flush=True)
            path.write_text(json.dumps(report, indent=2) + "\n")


if __name__ == "__main__":
    main()
