from pathlib import Path

DB_DIR = Path(config["database_dir"]).expanduser().resolve()
OUTDIR = str(Path(config["output_dir"]).expanduser().resolve())
GENOME_FASTA = (str(Path(config["genome_fasta"]).expanduser().resolve())
                if config.get("genome_fasta") else None)
if GENOME_FASTA:
    PROTEIN_FASTA = f"{OUTDIR}/prodigal_proteins.faa"
else:
    PROTEIN_FASTA = str(Path(config["protein_fasta"]).expanduser().resolve())
SELECTED_DBS = set(config.get("databases", ["kofam"]))
ADD_PATHWAYS = str(config.get("add_pathways", "false")).lower() in ("true", "1", "yes")
ADD_SPECIALISATIONS = str(config.get("add_specialisations", "false")).lower() in ("true", "1", "yes")

targets = []
supplementary_targets = []

if GENOME_FASTA:
    include: "rules/predict_genes.smk"
    supplementary_targets.extend([
        f"{OUTDIR}/prodigal_proteins.faa",
        f"{OUTDIR}/prodigal_genes.fna",
        f"{OUTDIR}/prodigal_genes.gff",
    ])

if "dbcan" in SELECTED_DBS:
    DBCAN_DIR = str(DB_DIR / "dbcan")
    targets.append(f"{OUTDIR}/dbcan_overview.tsv")
    include: "rules/annotate_dbcan.smk"
    supplementary_targets.extend(rules.annotate_dbcan.output.raw)

if "kofam" in SELECTED_DBS:
    KOFAM_DIR = str(DB_DIR / "kofam")
    targets.append(f"{OUTDIR}/kofam_annotations.tsv")
    include: "rules/annotate_kofam.smk"

if "deepkoala" in SELECTED_DBS:
    DEEPKOALA_DIR = str(DB_DIR / "deepkoala")
    targets.append(f"{OUTDIR}/deepkoala_annotations.tsv")
    include: "rules/annotate_deepkoala.smk"

if "eggnog" in SELECTED_DBS:
    EGGNOG_DIR = str(DB_DIR / "eggnog")
    targets.append(f"{OUTDIR}/eggnog_annotations.tsv")
    include: "rules/annotate_eggnog.smk"

if targets:
    include: "rules/integrate.smk"
    if ADD_PATHWAYS:
        include: "rules/pathway.smk"
    all_targets = targets + supplementary_targets + [f"{OUTDIR}/kolach_annotations.tsv", f"{OUTDIR}/kolach_evidence.tsv"]
    if ADD_SPECIALISATIONS:
        if "dbcan" not in SELECTED_DBS:
            raise ValueError("add_specialisations requires dbcan in databases (CAZy substrate evidence)")
        GRAFTM_DIR = str(DB_DIR / "graftm")
        include: "rules/annotate_graftm.smk"
        include: "rules/specialise.smk"
        all_targets += [f"{OUTDIR}/{filename}" for filename in SPECIALISATION_FILES]
else:
    all_targets = []

localrules: all

rule all:
    default_target: True
    input:
        all_targets
