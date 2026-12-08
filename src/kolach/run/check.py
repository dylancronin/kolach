"""Environment, database, and Slurm preflight checks (`kolach check`)."""

from importlib import metadata
import json
from pathlib import Path
import platform
import re
import shutil
import sys

from kolach import package_version
from kolach.run.manifest import _executable_version, _package_version

EXIT_PASS = 0
EXIT_WARN = 1
EXIT_FAIL = 2

STATUS_EXIT_CODES = {
    "pass": EXIT_PASS,
    "warn": EXIT_WARN,
    "fail": EXIT_FAIL,
}


def _check_item(name: str, status: str, detail: str, **extra) -> dict:
    item = {"name": name, "status": status, "detail": detail}
    item.update(extra)
    return item


def _check_package_tool(name: str, package: str, *, required: bool = False, executable: str | None = None) -> dict:
    version = _package_version(package)
    exe_path = shutil.which(executable) if executable else None
    if version and (executable is None or exe_path):
        detail = version if executable is None else f"{version} ({exe_path})"
        return _check_item(name, "ok", detail, version=version, path=exe_path)
    if version and executable and not exe_path:
        return _check_item(name, "warn", f"package {version} installed, but '{executable}' not in PATH",
                           version=version, path=None)
    if not version and exe_path:
        return _check_item(name, "ok", f"executable at {exe_path} (package metadata unavailable)",
                           version=None, path=exe_path)
    status = "fail" if required else "warn"
    missing = f"'{executable}' / package '{package}'" if executable else f"package '{package}'"
    return _check_item(name, status, f"{missing} not found", version=None, path=exe_path)


def _check_executable_tool(name: str, command: list[str], *, pattern: str | None = None,
                           required: bool = False, optional_info: bool = False) -> dict:
    exe_path = shutil.which(command[0])
    if not exe_path:
        status = "fail" if required else ("info" if optional_info else "warn")
        return _check_item(name, status, f"'{command[0]}' not found in PATH", version=None, path=None)
    version = _executable_version(command, pattern=pattern)
    detail = version or f"found at {exe_path}"
    return _check_item(name, "ok", detail, version=version, path=exe_path)


def _check_pyrodigal() -> dict:
    from kolach.methods import prodigal

    try:
        prodigal.check_dependencies()
    except ImportError as exc:
        return _check_item("pyrodigal", "warn", str(exc), version=None)
    version = _package_version("pyrodigal")
    return _check_item("pyrodigal", "ok", version or "installed", version=version)


def _check_torch() -> dict:
    version = _package_version("torch")
    if not version:
        return _check_item("torch", "warn", "package 'torch' not found", version=None, cuda_available=False, devices=[])
    try:
        import torch

        cuda_available = bool(torch.cuda.is_available())
        devices = [torch.cuda.get_device_name(i) for i in range(torch.cuda.device_count())] if cuda_available else []
    except Exception as exc:  # pragma: no cover - defensive against broken torch builds
        return _check_item("torch", "warn", f"{version} (import error: {exc})",
                           version=version, cuda_available=False, devices=[])
    if cuda_available:
        device_desc = ", ".join(devices) if devices else "GPU available"
        detail = f"{version} (CUDA available: {device_desc})"
    else:
        detail = f"{version} (CPU only; CUDA unavailable)"
    return _check_item("torch", "ok", detail, version=version, cuda_available=cuda_available, devices=devices)


def check_tools() -> list[dict]:
    """Check installed Python packages, external executables, and GPU availability."""
    py_ver = platform.python_version()
    py_ok = sys.version_info >= (3, 11)
    tools = [
        _check_item("python", "ok" if py_ok else "warn",
                    py_ver if py_ok else f"{py_ver} (kolach targets Python >= 3.11)", version=py_ver),
        _check_package_tool("snakemake", "snakemake", required=True, executable="snakemake"),
        _check_package_tool("polars", "polars", required=True),
        _check_package_tool("pyhmmer", "pyhmmer"),
        _check_executable_tool("hmmer", ["hmmsearch", "-h"], pattern=r"HMMER \S+"),
        _check_package_tool("emapper.py", "eggnog-mapper", executable="emapper.py"),
        _check_executable_tool("diamond", ["diamond", "--version"]),
        _check_executable_tool("mmseqs", ["mmseqs", "version"], optional_info=True),
        _check_package_tool("deepkoala", "deepkoala"),
        _check_torch(),
        _check_package_tool("dbcan", "dbcan"),
        _check_package_tool("graftM", "graftm", executable="graftM"),
        _check_executable_tool("pplacer", ["pplacer", "--version"]),
        _check_pyrodigal(),
    ]
    return tools


def _check_eggnog(directory: Path) -> dict:
    from kolach.methods.eggnog import ANNOTATION_DATABASE_FILES, DIAMOND_DATABASE, database_file_present, mmseqs_database

    if directory.exists() and not directory.is_dir():
        return _check_item("eggnog", "fail", f"expected directory, found file: {directory}")
    if not directory.exists() or not any(directory.iterdir()):
        return _check_item("eggnog", "warn", "not downloaded")
    missing = [name for name in ANNOTATION_DATABASE_FILES if not database_file_present(directory / name)]
    diamond = database_file_present(directory / DIAMOND_DATABASE)
    mmseqs = mmseqs_database(directory) is not None
    if not diamond and not mmseqs:
        missing.append(f"{DIAMOND_DATABASE} or a complete MMseqs database")
    if missing:
        return _check_item("eggnog", "fail", f"incomplete (missing or empty {', '.join(missing)})",
                           diamond=False, mmseqs=False)
    modes = [name for name, present in (("diamond", diamond), ("mmseqs", mmseqs)) if present]
    return _check_item("eggnog", "ok", f"database files present ({' + '.join(modes)})", diamond=diamond, mmseqs=mmseqs)


def check_databases(database_dir) -> list[dict]:
    """Check database completeness and cache validity in `database_dir`."""
    root = Path(database_dir).expanduser()
    if not root.is_dir():
        return [_check_item("database_dir", "fail", f"directory not found: {root}")]

    results: list[dict] = []

    # KOfam
    kofam = root / "kofam"
    if kofam.exists() and not kofam.is_dir():
        results.append(_check_item("kofam", "fail", f"expected directory, found file: {kofam}"))
    else:
        has_profiles = (kofam / "profiles.hmm").is_file()
        has_ko_list = (kofam / "ko_list").is_file()
        if has_profiles and has_ko_list:
            results.append(_check_item("kofam", "ok", "profiles.hmm and ko_list present"))
        elif not kofam.exists() or (not has_profiles and not has_ko_list):
            results.append(_check_item("kofam", "warn", "not downloaded"))
        else:
            missing = [n for n, ok in (("profiles.hmm", has_profiles), ("ko_list", has_ko_list)) if not ok]
            results.append(_check_item("kofam", "fail", f"incomplete (missing {', '.join(missing)})"))

    results.append(_check_eggnog(root / "eggnog"))

    # DeepKOALA
    deepkoala = root / "deepkoala"
    if deepkoala.exists() and not deepkoala.is_dir():
        results.append(_check_item("deepkoala", "fail", f"expected directory, found file: {deepkoala}"))
    else:
        releases = sorted(child.name for child in deepkoala.iterdir()
                          if child.is_dir() and re.fullmatch(r"\d{6}", child.name)) if deepkoala.is_dir() else []
        complete = [name for name in releases if (deepkoala / name / "manifest.json").is_file()]
        if not releases:
            results.append(_check_item("deepkoala", "warn", "not downloaded"))
        elif complete and complete[-1] != releases[-1]:
            # An interrupted newer download does not break an older complete release.
            results.append(_check_item("deepkoala", "warn",
                                       f"release {complete[-1]} complete; newer release {releases[-1]} incomplete "
                                       "(missing manifest.json; 'latest' resolves to it)", release=complete[-1]))
        elif complete:
            results.append(_check_item("deepkoala", "ok", f"release {releases[-1]} complete", release=releases[-1]))
        else:
            results.append(_check_item("deepkoala", "fail", f"release {releases[-1]} incomplete (missing manifest.json)",
                                       release=releases[-1]))

    # dbCAN
    from kolach.methods.dbcan import ASSETS

    dbcan = root / "dbcan"
    if dbcan.exists() and not dbcan.is_dir():
        results.append(_check_item("dbcan", "fail", f"expected directory, found file: {dbcan}"))
    else:
        present_assets = [name for name in ASSETS if (dbcan / name).is_file()] if dbcan.is_dir() else []
        if len(present_assets) == len(ASSETS):
            results.append(_check_item("dbcan", "ok", f"all {len(ASSETS)} assets present"))
        elif not present_assets and (not dbcan.exists() or not any(dbcan.iterdir())):
            results.append(_check_item("dbcan", "warn", "not downloaded"))
        else:
            missing = [name for name in ASSETS if name not in present_assets]
            results.append(_check_item("dbcan", "fail", f"incomplete (missing {', '.join(missing)})"))

    # GraftM
    graftm = root / "graftm"
    if graftm.exists() and not graftm.is_dir():
        results.append(_check_item("graftm", "fail", f"expected directory, found file: {graftm}"))
    else:
        has_complete = (graftm / ".download_complete").is_file()
        has_manifest = (graftm / "manifest.json").is_file()
        if has_complete and has_manifest:
            results.append(_check_item("graftm", "ok", "complete"))
        elif not graftm.exists() or not any(graftm.iterdir()):
            results.append(_check_item("graftm", "warn", "not downloaded"))
        else:
            missing = [n for n, ok in ((".download_complete", has_complete), ("manifest.json", has_manifest)) if not ok]
            results.append(_check_item("graftm", "fail", f"incomplete (missing {', '.join(missing)})"))

    # KEGG hierarchy (ko00001.json)
    from kolach.kegg.pathways import is_valid_hierarchy_json

    hierarchy = root / "ko00001.json"
    if not hierarchy.is_file():
        results.append(_check_item("ko00001.json", "warn", "not downloaded"))
    elif is_valid_hierarchy_json(hierarchy):
        results.append(_check_item("ko00001.json", "ok", "valid"))
    else:
        results.append(_check_item("ko00001.json", "fail", "invalid JSON hierarchy"))

    # KEGG modules cache (kegg_modules.json)
    from kolach.metabolism.modules import MODULES_CACHE, load_kegg_modules

    modules_path = root / MODULES_CACHE
    if not modules_path.is_file():
        results.append(_check_item(MODULES_CACHE, "warn", "not downloaded"))
    else:
        try:
            modules, _ = load_kegg_modules(modules_path)
        except (OSError, ValueError) as exc:
            results.append(_check_item(MODULES_CACHE, "fail", f"invalid: {exc}"))
        else:
            results.append(_check_item(MODULES_CACHE, "ok", f"valid ({len(modules)} modules)"))

    # KEGG maps cache (kegg_maps.json)
    from kolach.kegg.maps import MAPS_CACHE, load_kegg_maps

    maps_path = root / MAPS_CACHE
    if not maps_path.is_file():
        results.append(_check_item(MAPS_CACHE, "warn", "not downloaded"))
    else:
        try:
            cache = load_kegg_maps(maps_path)
        except (OSError, ValueError) as exc:
            results.append(_check_item(MAPS_CACHE, "fail", f"invalid: {exc}"))
        else:
            count = len(cache.get("maps") or {})
            results.append(_check_item(MAPS_CACHE, "ok", f"valid ({count} maps)"))

    return results


def check_slurm(slurm_profile=None) -> list[dict]:
    """Check `sbatch`, the Snakemake Slurm executor plugin, and the Slurm profile."""
    from kolach.cli import SLURM_PROFILE, check_slurm_extra, load_profile, profile_default_resources

    explicit = slurm_profile is not None
    results: list[dict] = []

    sbatch = shutil.which("sbatch")
    if sbatch:
        results.append(_check_item("sbatch", "ok", sbatch, path=sbatch))
    else:
        results.append(_check_item("sbatch", "warn" if explicit else "info", "not found in PATH", path=None))

    try:
        plugin_version = metadata.version("snakemake-executor-plugin-slurm")
    except metadata.PackageNotFoundError:
        plugin_version = None
    if plugin_version:
        results.append(_check_item("snakemake-executor-plugin-slurm", "ok", plugin_version, version=plugin_version))
    else:
        results.append(_check_item("snakemake-executor-plugin-slurm", "warn" if explicit else "info",
                                   "not installed", version=None))

    profile = Path(slurm_profile).expanduser().resolve() if explicit else SLURM_PROFILE
    config_yaml = profile / "config.yaml"
    if not config_yaml.is_file():
        results.append(_check_item("slurm_profile", "fail", f"config.yaml not found in {profile}", path=str(profile)))
    else:
        try:
            load_profile(profile)
            profile_default_resources(profile)
            check_slurm_extra(profile)
        except (OSError, ValueError, AttributeError) as exc:
            results.append(_check_item("slurm_profile", "fail", f"invalid profile ({profile}): {exc}",
                                       path=str(profile)))
        else:
            label = str(profile) if explicit else f"bundled ({profile})"
            results.append(_check_item("slurm_profile", "ok", f"valid: {label}", path=str(profile)))

    return results


def run_checks(*, database_dir=None, slurm_profile=None) -> dict:
    """Run all requested checks and return a structured report with overall status and exit code."""
    tools = check_tools()
    databases = check_databases(database_dir) if database_dir is not None else None
    slurm = check_slurm(slurm_profile=slurm_profile)

    all_items = [*tools, *(databases or []), *slurm]
    statuses = {item["status"] for item in all_items}
    if "fail" in statuses:
        overall = "fail"
    elif "warn" in statuses:
        overall = "warn"
    else:
        overall = "pass"

    return {
        "kolach_version": package_version(),
        "status": overall,
        "exit_code": STATUS_EXIT_CODES[overall],
        "tools": tools,
        "databases": databases,
        "slurm": slurm,
    }


def format_check_report(report: dict, *, as_json: bool = False) -> str:
    """Format a check report as JSON or aligned human-readable text."""
    if as_json:
        return json.dumps(report, indent=2)

    lines = [f"kolach {report['kolach_version']} environment check"]

    def add_section(title: str, items: list[dict]):
        lines.append(f"\n{title}:")
        for item in items:
            tag = item["status"].upper()
            lines.append(f"  [{tag:4s}] {item['name']}: {item['detail']}")

    add_section("Tools", report["tools"])
    if report["databases"] is not None:
        add_section("Databases", report["databases"])
    add_section("Slurm", report["slurm"])
    lines.append(f"\nOverall status: {report['status'].upper()} (exit code {report['exit_code']})")
    return "\n".join(lines)
