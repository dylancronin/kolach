"""Run database downloads and refreshes."""
from pathlib import Path
import sys

from kolach.run.config import download_config
from kolach.utils.logging import get_logger

logger = get_logger(__name__)


def run(parser, args, slurm_args, *, run_workflow):
    if not args.databases and not args.refresh_kegg:
        parser.error("--databases is required unless --refresh-kegg is given")
    if args.eggnog_mmseqs and "eggnog" not in (args.databases or ()):
        parser.error("--eggnog-mmseqs requires 'eggnog' in --databases")
    config = download_config(args)
    # A dry run resolves the release best-effort, so it still previews offline
    # (the workflow would otherwise query GenomeNet itself).
    if (slurm_args or args.dry_run) and "deepkoala" in config["databases"]:
        from kolach.methods.deepkoala import resolve_release

        try:
            config["deepkoala_release"] = resolve_release(args.deepkoala_release)
        except (OSError, ValueError) as exc:
            if not args.dry_run:
                parser.exit(1, f"kolach download: error: {exc}\n")
            logger.warning(
                "could not resolve the DeepKOALA release (%s); previewing it as '%s'",
                exc, args.deepkoala_release,
            )
        config["deepkoala_release_resolved"] = True
    # A download is done when its files exist: without mtime-only triggers, a
    # kolach upgrade that edits a rule would re-download (and need network).
    extra = ["--rerun-triggers", "mtime"]
    force_rules = []
    if args.refresh_kegg:
        # The KEGG outputs are update() files, so forcing them keeps the old copy
        # until the replacement is validated; --keep-going tries both refreshes.
        force_rules.extend(["download_kegg_hierarchy", "download_kegg_modules", "download_kegg_maps"])
    if "eggnog" in config["databases"]:
        from kolach.databases.discovery import inspect_eggnog
        from kolach.methods.eggnog import MMSEQS_COMPLETE

        eggnog_dir = Path(args.database_dir).expanduser() / "eggnog"
        assets = inspect_eggnog(eggnog_dir)
        if (eggnog_dir / ".download_complete").is_file() and "diamond" not in assets.modes:
            force_rules.append("download_eggnog")
        if args.eggnog_mmseqs and (eggnog_dir / MMSEQS_COMPLETE).is_file() and not assets.mmseqs:
            force_rules.append("download_eggnog_mmseqs")
    if force_rules:
        extra += ["--forcerun", *force_rules]
    if args.refresh_kegg:
        extra.append("--keep-going")
    if args.dry_run:
        extra.append("-n")
    returncode = run_workflow("download.smk", config, cores=1, slurm_args=slurm_args,
                              config_dir=Path(args.database_dir) / ".kolach", extra_args=extra,
                              quiet=args.quiet, debug=args.debug)
    if returncode != 0:
        sys.exit(returncode)
