from pathlib import Path

from kolach.utils.logging import configure_logging

configure_logging(quiet=config.get("kolach_quiet", False), debug=config.get("kolach_debug", False))

DB_DIR = Path(config["database_dir"]).expanduser().resolve()
SELECTED_DBS = set(config.get("databases", []))

targets = []

if "dbcan" in SELECTED_DBS:
    DBCAN_DIR = str(DB_DIR / "dbcan")
    from kolach.methods.dbcan import ASSETS
    targets.extend([f"{DBCAN_DIR}/.download_complete", f"{DBCAN_DIR}/manifest.json"])
    targets.extend(f"{DBCAN_DIR}/{name}" for name in ASSETS)
    include: "rules/download_dbcan.smk"

if "graftm" in SELECTED_DBS:
    GRAFTM_DIR = str(DB_DIR / "graftm")
    targets.extend([f"{GRAFTM_DIR}/.download_complete", f"{GRAFTM_DIR}/manifest.json"])
    include: "rules/download_graftm.smk"

if "eggnog" in SELECTED_DBS:
    from kolach.methods.eggnog import MMSEQS_COMPLETE

    EGGNOG_DIR = str(DB_DIR / "eggnog")
    targets.append(f"{EGGNOG_DIR}/.download_complete")
    if config.get("eggnog_mmseqs"):
        targets.append(f"{EGGNOG_DIR}/{MMSEQS_COMPLETE}")
    include: "rules/download_eggnog.smk"

if "kofam" in SELECTED_DBS:
    KOFAM_DIR = str(DB_DIR / "kofam")
    targets.append(f"{KOFAM_DIR}/.download_complete")
    include: "rules/download_kofam.smk"

if "deepkoala" in SELECTED_DBS:
    from kolach.methods.deepkoala import resolve_release

    DEEPKOALA_DIR = str(DB_DIR / "deepkoala")
    # Resolve 'latest' now so a newly published release becomes a new target
    # instead of being masked by an existing download marker. Under --executor
    # slurm the CLI resolves it once, so submitted jobs neither query GenomeNet
    # again nor pick up a release published mid-run.
    if config.get("deepkoala_release_resolved"):
        DEEPKOALA_RELEASE = str(config["deepkoala_release"])
    else:
        DEEPKOALA_RELEASE = resolve_release(config.get("deepkoala_release", "latest"))
    targets.append(f"{DEEPKOALA_DIR}/{DEEPKOALA_RELEASE}/manifest.json")
    include: "rules/download_deepkoala.smk"

if targets or config.get("refresh_kegg"):
    # KEGG Orthology hierarchy, modules and maps (--add-pathways, --add-specialisations,
    # --add-report), fetched up front so the annotation workflow does not need network
    # access. `--refresh-kegg` alone fetches only these files (the CLI force-runs their rules).
    KEGG_HIERARCHY = str(DB_DIR / "ko00001.json")
    from kolach.kegg.maps import MAPS_CACHE
    from kolach.metabolism.modules import MODULES_CACHE

    KEGG_MODULES = str(DB_DIR / MODULES_CACHE)
    # Map geometry for `kolach report` / `annotate --add-report`.
    KEGG_MAPS = str(DB_DIR / MAPS_CACHE)
    targets.extend([KEGG_HIERARCHY, KEGG_MODULES, KEGG_MAPS])
    include: "rules/download_kegg.smk"

localrules: all

rule all:
    default_target: True
    input:
        targets
