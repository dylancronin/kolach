"""Run manifest for `kolach annotate`: what produced an output directory.

`kolach_run.json` records the kolach and tool versions, the command and
workflow settings, a SHA-256 of every input FASTA, the release of each database
used, and a SHA-256 of each output the run's settings produce. KO calls depend
on the KOfam, eggNOG and DeepKOALA releases, so an output directory has to say
which it used.

It is written by the CLI after Snakemake succeeds and removed before a run
starts, so it only ever describes a complete set of outputs. Database records
describe the databases at the end of the run; Snakemake reruns a step whose
database inputs changed (the DeepKOALA rule takes the resolved release's
manifest as an input), so they are the databases the outputs came from.
"""
from datetime import datetime, timezone
import glob
import hashlib
from importlib import metadata
import json
import os
from pathlib import Path
import re
import shutil
import sqlite3
import subprocess
import tempfile

from kolach import package_version
from kolach.utils.download import set_default_permissions
from kolach.run.genomes import GENE_TABLES, GENOME_TABLES, MARKERS_TABLE
from kolach.run.layout import output_path

RUN_MANIFEST = "kolach_run.json"
MANIFEST_VERSION = 1
TOOL_TABLES = {
    "kofam": "kofam_annotations.tsv", "eggnog": "eggnog_annotations.tsv",
    "deepkoala": "deepkoala_annotations.tsv", "dbcan": "dbcan_overview.tsv",
}
PACKAGES = {
    "kofam": ["pyhmmer"],
    "eggnog": ["eggnog-mapper"],
    "deepkoala": ["deepkoala", "torch"],
    "dbcan": ["dbcan"],
}
# Executable -> (command printing its version, pattern picking the version text).
EXECUTABLES = {
    "diamond": (["diamond", "--version"], None),
    "mmseqs": (["mmseqs", "version"], None),
    "pplacer": (["pplacer", "--version"], None),
    "hmmsearch": (["hmmsearch", "-h"], r"HMMER \S+"),
}
_CHUNK = 1 << 20
_UNSET = object()


def sha256(path) -> str:
    digest = hashlib.sha256()
    with open(path, "rb") as handle:
        for block in iter(lambda: handle.read(_CHUNK), b""):
            digest.update(block)
    return digest.hexdigest()


def file_record(path, *, hash_contents=True) -> dict:
    """Path, size and (unless `hash_contents` is false) SHA-256 of a file.

    Large databases (HMM profiles, DIAMOND and MMseqs2 indexes) are recorded by
    size and modification time instead: hashing them would add minutes to every
    run, and their release is identified by the download manifest.
    """
    path = Path(path).expanduser().resolve()
    stat = path.stat()
    record = {"path": str(path), "size": stat.st_size}
    if hash_contents:
        record["sha256"] = sha256(path)
    else:
        record["modified"] = datetime.fromtimestamp(stat.st_mtime, timezone.utc).isoformat(timespec="seconds")
    return record


def _optional_file(path, **options):
    return file_record(path, **options) if Path(path).is_file() else None


def _json_file(path):
    path = Path(path)
    if not path.is_file():
        return None
    try:
        return json.loads(path.read_text(encoding="utf-8"))
    except (OSError, ValueError):
        return {"unreadable": str(path)}


def _truthy(value) -> bool:
    return str(value).lower() in ("true", "1", "yes")


def eggnog_db_version(path):
    """The version eggNOG-mapper reads from eggnog.db (`SELECT * FROM version`), or None."""
    path = Path(path)
    if not path.is_file():
        return None
    try:
        connection = sqlite3.connect(f"file:{path}?mode=ro", uri=True)
        try:
            row = connection.execute("SELECT * FROM version LIMIT 1").fetchone()
        finally:
            connection.close()
    except sqlite3.Error:
        return None
    return str(row[0]) if row else None


def deepkoala_release(directory, release="latest"):
    """The local release annotate_deepkoala uses: the newest YYYYMM directory for 'latest'."""
    directory = Path(directory)
    if str(release) != "latest":
        return str(release)
    releases = sorted(child.name for child in directory.iterdir()
                      if child.is_dir() and re.fullmatch(r"\d{6}", child.name)) if directory.is_dir() else []
    return releases[-1] if releases else None


def database_records(config: dict) -> dict:
    """Release and file records for each database the run used."""
    root = Path(config["database_dir"]).expanduser().resolve()
    databases = list(config.get("databases") or [])
    records = {}
    if "kofam" in databases:
        records["kofam"] = {
            "download_manifest": _json_file(root / "kofam" / "manifest.json"),
            "ko_list": _optional_file(root / "kofam" / "ko_list"),
            "profiles": _optional_file(root / "kofam" / "profiles.hmm", hash_contents=False),
        }
    if "eggnog" in databases:
        eggnog = root / "eggnog"
        mode = config.get("eggnog_mode", "diamond")
        if mode == "mmseqs":
            search = {Path(name).name: file_record(name, hash_contents=False)
                      for name in sorted(glob.glob(str(eggnog / "eggnog.db.mmseqs*"))) if Path(name).is_file()}
        else:
            search = {"eggnog_proteins.dmnd": _optional_file(eggnog / "eggnog_proteins.dmnd", hash_contents=False)}
        records["eggnog"] = {
            "eggnog_db_version": eggnog_db_version(eggnog / "eggnog.db"),
            "mode": mode,
            "download_manifest": _json_file(eggnog / "manifest.json"),
            "eggnog_db": _optional_file(eggnog / "eggnog.db", hash_contents=False),
            "search_db": search,
        }
    if "deepkoala" in databases:
        release = deepkoala_release(root / "deepkoala", config.get("deepkoala_release", "latest"))
        records["deepkoala"] = {
            "requested_release": str(config.get("deepkoala_release", "latest")),
            "release": release,
            "model": config.get("deepkoala_model", "full"),
            "download_manifest": _json_file(root / "deepkoala" / release / "manifest.json") if release else None,
        }
    if "dbcan" in databases:
        records["dbcan"] = {"download_manifest": _json_file(root / "dbcan" / "manifest.json")}
    if _truthy(config.get("add_specialisations")):
        records["graftm"] = {"download_manifest": _json_file(root / "graftm" / "manifest.json")}
    if _truthy(config.get("add_specialisations")) or _truthy(config.get("add_report")):
        from kolach.metabolism.modules import MODULES_CACHE

        records["kegg_modules"] = _optional_file(root / MODULES_CACHE)
    if _truthy(config.get("add_pathways")) or _truthy(config.get("add_report")) or _truthy(config.get("add_genome_plot")):
        records["kegg_hierarchy"] = _optional_file(root / "ko00001.json")
    if _truthy(config.get("add_report")):
        from kolach.kegg.maps import MAPS_CACHE

        records["kegg_maps"] = _optional_file(root / MAPS_CACHE)
    return records


def _package_version(name):
    try:
        version = metadata.version(name)
    except metadata.PackageNotFoundError:
        return None
    # A git install (eggNOG-mapper, DeepKOALA) is identified by its commit, not its version string.
    try:
        direct = json.loads(metadata.distribution(name).read_text("direct_url.json") or "null")
    except (OSError, ValueError):
        direct = None
    commit = ((direct or {}).get("vcs_info") or {}).get("commit_id") if isinstance(direct, dict) else None
    return f"{version} (git {commit})" if commit else version


def _executable_version(command, pattern=None):
    if not shutil.which(command[0]):
        return None
    try:
        result = subprocess.run(command, capture_output=True, text=True, timeout=30)
    except (OSError, subprocess.SubprocessError):
        return None
    # prodigal prints its version to stderr.
    text = (result.stdout or result.stderr).strip()
    if pattern:
        match = re.search(pattern, text)
        return match.group(0) if match else None
    lines = text.splitlines()
    return lines[0].strip() if lines else None


def tool_versions(config: dict, predicted_genes: bool) -> dict:
    """Versions of the Python packages and executables the run's steps used."""
    databases = list(config.get("databases") or [])
    packages = ["snakemake", "polars"]
    for db in databases:
        packages.extend(PACKAGES.get(db, []))
    executables = []
    if "eggnog" in databases:
        executables.append("mmseqs" if config.get("eggnog_mode") == "mmseqs" else "diamond")
    if "dbcan" in databases:
        executables.append("diamond")
    if predicted_genes:
        packages.append("pyrodigal")
    if _truthy(config.get("add_specialisations")):
        packages.append("graftm")
        executables.extend(["pplacer", "hmmsearch"])
    return {
        "packages": {name: _package_version(name) for name in dict.fromkeys(packages)},
        "executables": {name: _executable_version(*EXECUTABLES[name]) for name in dict.fromkeys(executables)},
    }


def run_outputs(config: dict, predicted_genes: bool) -> list[str]:
    """The names of the files one annotation run keeps, before applying the layout."""
    databases = list(config.get("databases") or [])
    keep_tools = _truthy(config.get("keep_tool_outputs"))
    names = [table for db, table in TOOL_TABLES.items() if db in databases] if keep_tools else []
    if "dbcan" in databases and _truthy(config.get("dbcan_keep_raw")):
        from kolach.methods.dbcan import RAW_OUTPUTS

        names += list(RAW_OUTPUTS)
    if predicted_genes:
        names += ["prodigal_proteins.faa", "prodigal_genes.fna", "prodigal_genes.gff"]
    names += list(GENE_TABLES)
    if _truthy(config.get("add_specialisations")):
        tables = [name for name in GENOME_TABLES
                  if name != "kolach_kegg_module_matrix.tsv" or _truthy(config.get("write_matrices"))]
        if keep_tools:
            names.append("kolach_graftm_markers.tsv.log")
        names += [MARKERS_TABLE, "kolach_specialisation_metadata.json", *tables]
    return names


def output_records(config: dict, genomes, predicted_genes: bool) -> dict:
    """{path relative to the output directory: file record, or None if missing} for the run's outputs."""
    output_dir = Path(config["output_dir"]).expanduser().resolve()
    names = run_outputs(config, predicted_genes)
    combined_names = {*GENE_TABLES, *GENOME_TABLES, MARKERS_TABLE, "kolach_specialisation_metadata.json"}
    if len(genomes) > 1:
        per_genome_names = [name for name in names if name not in combined_names]
        if _truthy(config.get("add_specialisations")) and _truthy(config.get("keep_tool_outputs")):
            per_genome_names.append(MARKERS_TABLE)
        relative = [output_path(".", name, genome=genome["name"])
                    for genome in genomes for name in per_genome_names]
        relative += [output_path(".", name) for name in names if name in combined_names]
    else:
        relative = [output_path(".", name) for name in names]
    if _truthy(config.get("add_report")):
        from kolach.report.viewer import REPORT_FILE

        # One viewer for the whole run, under visualizations/.
        relative.append(output_path(".", REPORT_FILE))
    if _truthy(config.get("add_genome_plot")):
        from kolach.report.viewer import GENOME_PLOT_FILE

        relative.append(output_path(".", GENOME_PLOT_FILE))
    return {path.as_posix(): _optional_file(output_dir / path) for path in relative}


def build_run_manifest(config: dict, *, argv, genomes, input_type, qc_summary=_UNSET) -> dict:
    predicted_genes = input_type == "genome"
    if qc_summary is _UNSET:
        from kolach.run.summary import compute_qc_summary

        qc_summary = compute_qc_summary(config["output_dir"],
                                        include_specialisations=_truthy(config.get("add_specialisations")))
    return {
        "manifest_version": MANIFEST_VERSION,
        "kolach_version": package_version(),
        "created": datetime.now(timezone.utc).isoformat(timespec="seconds"),
        "command": list(argv),
        "input_type": input_type,
        "inputs": [{"genome": genome["name"], **file_record(genome["fasta"])} for genome in genomes],
        "gene_genome_map": _optional_file(config["gene_genome_map"]) if config.get("gene_genome_map") else None,
        "metadata": _optional_file(config["metadata"]) if config.get("metadata") else None,
        "settings": {key: value for key, value in config.items() if key != "genomes"},
        "databases": database_records(config),
        "tools": tool_versions(config, predicted_genes),
        "outputs": output_records(config, genomes, predicted_genes),
        "qc_summary": qc_summary,
    }


def remove_run_manifest(path) -> None:
    Path(path).unlink(missing_ok=True)


def write_run_manifest(path, config: dict, *, argv, genomes, input_type, qc_summary=_UNSET) -> Path:
    """Build the manifest and write it atomically to `path` (whose directory the workflow created)."""
    path = Path(path)
    manifest = build_run_manifest(config, argv=argv, genomes=genomes, input_type=input_type, qc_summary=qc_summary)
    fd, temporary = tempfile.mkstemp(prefix=f".{path.name}.", dir=path.parent)
    try:
        with os.fdopen(fd, "w", encoding="utf-8") as handle:
            json.dump(manifest, handle, indent=2)
            handle.write("\n")
        set_default_permissions(temporary)
        os.replace(temporary, path)
    except BaseException:
        Path(temporary).unlink(missing_ok=True)
        raise
    return path
