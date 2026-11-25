"""Shared paths and helpers for the pandas migration parity and benchmark runners."""

import json
import math
import os
from pathlib import Path
import resource

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
WORK = HERE / "work"
BASELINE_SRC = HERE / "baseline" / "src"
# The validated candidate, ba8d27e (git archive, ignored): integrate.py has since been
# rewritten with a different API, so this checkout's src no longer runs these scenarios.
CANDIDATE_SRC = HERE / "candidate" / "src"
SYNCOMM = ROOT / "tests" / "annoguild_validation" / "syncomm"
SYNCOMM_OUT = SYNCOMM / "kolach_output"
KEGG_DB = Path("/fs/scratch/PDS0325/Cronin/kolach-db")
PYTHON = os.environ.get("KOLACH_PYTHON", "/fs/ess/PDS0325/bioinformatic_tools/miniforge3/envs/kolach/bin/python")


def verify_source():
    """A missing archive must fail before the shared editable installation can serve as a baseline."""
    import kolach

    expected = Path(os.environ["PYTHONPATH"].split(os.pathsep)[0]) / "kolach" / "__init__.py"
    if Path(kolach.__file__).resolve() != expected.resolve():
        raise RuntimeError(f"Expected {expected}, imported {kolach.__file__}. See RESULTS.md for archive setup.")


def peak_memory_mib() -> float:
    """This process's peak resident memory. VmHWM is used on Linux because
    getrusage can report a parent's pre-exec high-water mark."""
    status = Path("/proc/self/status")
    if status.is_file():
        for line in status.read_text().splitlines():
            if line.startswith("VmHWM:"):
                return int(line.split()[1]) / 1024
    return resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 1024


def normalise(value):
    """A JSON-safe, order-preserving description of a returned value.

    Dictionaries keep their key order as a list of pairs only where the caller
    asks (see `ordered`); otherwise keys are sorted, because several historical
    results were filled from Python sets in hash order.
    """
    import numpy as np
    import pandas as pd

    if isinstance(value, pd.DataFrame):
        return {"DataFrame": {
            "columns": list(map(str, value.columns)), "dtypes": [str(d) for d in value.dtypes],
            "index": [normalise(v) for v in value.index.tolist()],
            "rows": [[normalise(v) for v in row] for row in value.itertuples(index=False, name=None)],
            "attrs": {key: normalise(item) for key, item in value.attrs.items()},
        }}
    if isinstance(value, pd.Series):
        return {"Series": [normalise(v) for v in value.tolist()], "dtype": str(value.dtype)}
    if isinstance(value, dict):
        return {"dict": sorted(([normalise(k), normalise(v)] for k, v in value.items()), key=json.dumps)}
    if isinstance(value, (set, frozenset)):
        return {"set": sorted((normalise(v) for v in value), key=json.dumps)}
    if isinstance(value, tuple):
        return {"tuple": [normalise(v) for v in value]}
    if isinstance(value, list):
        return [normalise(v) for v in value]
    if isinstance(value, Path):
        return {"Path": str(value)}
    if isinstance(value, (bool, np.bool_)):
        return {"bool": bool(value), "type": type(value).__name__}
    if isinstance(value, (int, np.integer)):
        return {"int": int(value), "type": type(value).__name__}
    if isinstance(value, (float, np.floating)):
        text = "nan" if math.isnan(value) else repr(float(value))
        return {"float": text, "type": type(value).__name__}
    if value is None or isinstance(value, str):
        return value
    return {"repr": repr(value), "type": type(value).__name__}


def ordered(mapping):
    """Keys of a mapping, recursively, in order (for results whose order is a contract)."""
    if isinstance(mapping, dict):
        return [[str(key), ordered(value)] for key, value in mapping.items()]
    return None
