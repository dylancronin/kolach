"""Snakemake workflow runner, Slurm profile/controller helpers, and preflight checks."""
import importlib
import json
import os
from pathlib import Path
import re
import shutil
import signal
import subprocess
import tempfile

from kolach.utils.logging import get_logger

logger = get_logger(__name__)

PACKAGE_ROOT = Path(__file__).parent.parent
SLURM_PROFILE = PACKAGE_ROOT / "workflows" / "profiles" / "slurm"
DEFAULT_SLURM_JOBS = 10


def load_profile(profile: Path) -> dict:
    """Settings of a Snakemake profile directory's config.yaml."""
    import yaml

    with open(profile / "config.yaml", encoding="utf-8") as handle:
        try:
            settings = yaml.safe_load(handle) or {}
        except yaml.YAMLError as exc:
            raise ValueError(f"invalid YAML in {profile / 'config.yaml'}: {exc}") from exc
    if not isinstance(settings, dict):
        raise ValueError(f"{profile / 'config.yaml'} must be a mapping of Snakemake options")
    return settings


def _resource_pairs(value) -> dict:
    """A profile resource setting (mapping, list or string of name=value) as a dict."""
    if not value:
        return {}
    if isinstance(value, dict):
        return {str(name): str(item) for name, item in value.items()}
    if isinstance(value, str):
        value = value.split()
    pairs = {}
    for item in value:
        name, sep, expression = str(item).partition("=")
        if not sep:
            raise ValueError(f"resource setting {item!r} is not name=value")
        pairs[name] = expression
    return pairs


def profile_default_resources(profile: Path) -> dict:
    """`default-resources` of a Snakemake profile as {name: expression}."""
    return _resource_pairs(load_profile(profile).get("default-resources"))


def check_slurm_extra(profile: Path) -> None:
    """Reject `slurm_extra` options the Slurm executor manages itself.

    The plugin raises for these (e.g. --comment, --qos, --mem) only once it tries
    to submit, and the controller then waits forever instead of exiting.
    """
    try:
        from snakemake_executor_plugin_slurm.validation import get_forbidden_slurm_options
    except ImportError:
        return
    settings = load_profile(profile)
    extras = [("default-resources", _resource_pairs(settings.get("default-resources")).get("slurm_extra"))]
    rule_resources = settings.get("set-resources") or {}
    if isinstance(rule_resources, dict):
        for rule, values in rule_resources.items():
            extras.append((f"set-resources {rule}", _resource_pairs(values).get("slurm_extra")))
    else:
        for item in ([rule_resources] if isinstance(rule_resources, str) else rule_resources):
            target, _, expression = str(item).partition("=")
            if target.endswith(":slurm_extra"):
                extras.append((f"set-resources {target.split(':')[0]}", expression))
    for where, extra in extras:
        if not extra:
            continue
        for pattern, option in get_forbidden_slurm_options().items():
            if re.search(pattern, extra):
                raise ValueError(
                    f"slurm_extra in {where} sets the {option} ({extra}), which the Slurm executor manages; "
                    "use the matching kolach option or profile resource instead")


def slurm_arguments(args) -> list:
    """Snakemake arguments that submit each non-local rule as its own Slurm job."""
    profile = Path(args.slurm_profile).expanduser().resolve() if args.slurm_profile else SLURM_PROFILE
    # A command-line --default-resources replaces the profile's whole map, so the
    # profile's own defaults are carried over. Snakemake evaluates resource values
    # as Python, so account and partition are quoted to stay literal strings
    # (e.g. a partition named 'all' or an account '0123').
    check_slurm_extra(profile)
    resources = profile_default_resources(profile)
    resources["slurm_account"] = repr(args.slurm_account)
    if args.slurm_partition:
        resources["slurm_partition"] = repr(args.slurm_partition)
    return [
        "--executor", "slurm",
        "--jobs", str(args.jobs or DEFAULT_SLURM_JOBS),
        "--workflow-profile", str(profile),
        "--default-resources", *(f"{name}={value}" for name, value in resources.items()),
    ]


def check_kegg_module_cache(database_dir) -> None:
    """Fail before launching the workflow if `kegg_modules.json` is missing or invalid."""
    from kolach.metabolism.modules import MODULES_CACHE, load_kegg_modules

    cache = Path(database_dir).expanduser() / MODULES_CACHE
    download_cmd = f"kolach download --databases dbcan graftm --database-dir {database_dir}"
    if not cache.is_file():
        raise ValueError(f"KEGG module cache {cache} is missing. Run `{download_cmd}`.")
    try:
        load_kegg_modules(cache)
    except ValueError as exc:
        raise ValueError(f"{exc}. Remove the invalid cache and run `{download_cmd}`.") from exc


def check_kegg_maps_cache(database_dir) -> None:
    """Fail before launching the workflow if `kegg_maps.json` is missing or invalid."""
    from kolach.kegg.maps import MAPS_CACHE, load_kegg_maps

    cache = Path(database_dir).expanduser() / MAPS_CACHE
    download_cmd = f"kolach download --refresh-kegg --database-dir {database_dir}"
    if not cache.is_file():
        raise ValueError(f"KEGG map cache {cache} is missing. Run `{download_cmd}`.")
    load_kegg_maps(cache)


def check_annotation_dependencies(databases, specialisations=False, genome=False) -> None:
    """Fail before launching the workflow if a selected method cannot run."""
    if genome:
        importlib.import_module("kolach.methods.prodigal").check_dependencies()
    for db in databases:
        importlib.import_module(f"kolach.methods.{db}").check_dependencies()
    if specialisations:
        importlib.import_module("kolach.methods.graftm").check_dependencies()


def run_workflow(snakefile: str, config: dict, cores: int, slurm_args=None, config_dir=None,
                 extra_args=(), *, quiet: bool = False, debug: bool = False) -> int:
    """Run a bundled Snakefile with `config` passed as a JSON config file.

    A config file (rather than `--config key=value`) keeps values typed and stops
    Snakemake from YAML-parsing paths and strings into other types.

    With `slurm_args`, heavy rules are submitted as Slurm jobs and `cores` only
    covers the local rules. Those jobs re-read the config file on other nodes, so
    it is written to `config_dir` (a shared directory) rather than /tmp, under a
    per-run name so another invocation cannot overwrite it mid-run. `extra_args`
    are passed to Snakemake unchanged (e.g. `--forcerun`). The config also passes
    the Kolach log settings to each process that runs the Snakefile.
    """
    if not shutil.which("snakemake"):
        raise FileNotFoundError(
            "The 'snakemake' executable was not found in PATH. "
            "Please activate the kolach conda environment."
        )
    snakefile_path = PACKAGE_ROOT / "workflows" / snakefile
    if slurm_args:
        config_dir = Path(config_dir).expanduser().resolve()
        config_dir.mkdir(parents=True, exist_ok=True)
        fd, config_path = tempfile.mkstemp(prefix=f"{Path(snakefile).stem}_config_", suffix=".json",
                                           dir=config_dir)
        os.chmod(config_path, 0o644)
    else:
        fd, config_path = tempfile.mkstemp(prefix="kolach_config_", suffix=".json")
    try:
        with os.fdopen(fd, "w", encoding="utf-8") as handle:
            json.dump({**config, "kolach_quiet": quiet, "kolach_debug": debug}, handle, indent=2)
        cmd = ["snakemake", "-s", str(snakefile_path), *extra_args]
        if not slurm_args:
            cmd += ["--cores", str(cores), "--configfile", config_path]
            logger.debug("Running workflow command: %s", " ".join(cmd))
            return subprocess.run(cmd).returncode
        cmd += ["--local-cores", str(cores), *slurm_args, "--configfile", config_path]
        logger.debug("Running Slurm controller command: %s", " ".join(cmd))
        return run_controller(cmd)
    finally:
        Path(config_path).unlink(missing_ok=True)


def run_controller(cmd) -> int:
    """Run a Slurm-executor Snakemake, cancelling its jobs if kolach is terminated.

    On SIGTERM (scancel, or the controller job reaching its walltime) Snakemake
    would keep waiting for its submitted jobs. SIGINT makes it cancel them and
    release its lock, so a later run of the same command can resume.
    """
    process = subprocess.Popen(cmd)

    def interrupt(signum, frame):
        process.send_signal(signal.SIGINT)

    previous = signal.signal(signal.SIGTERM, interrupt)
    try:
        while True:
            try:
                return process.wait()
            except KeyboardInterrupt:
                # Ctrl-C reaches Snakemake too; keep waiting for its cleanup.
                continue
    finally:
        signal.signal(signal.SIGTERM, previous)
