from pathlib import Path
import re

from kolach.run.genomes import genome_name
from kolach.run.layout import GENOME_SUMMARY, output_path
from kolach.run.summary import write_genome_summary
from kolach.utils.logging import configure_logging

configure_logging(quiet=config.get("kolach_quiet", False), debug=config.get("kolach_debug", False))

DB_DIR = Path(config["database_dir"]).expanduser().resolve()
OUTDIR = str(Path(config["output_dir"]).expanduser().resolve())
# Several genomes: config["genomes"] is [{name, fasta}] and config["input_type"]
# says whether each FASTA holds proteins or nucleotide contigs. Each genome is
# annotated independently (step outputs in genes/ and tools/<tool>/, per-genome
# consensus and metabolism tables in .per_genome/<name>/), so its results are the
# same as annotating that FASTA alone; combine_genomes concatenates the finished
# tables into the output root.
GENOMES = {str(genome["name"]): str(Path(genome["fasta"]).expanduser().resolve())
           for genome in config.get("genomes") or []}
MULTI_GENOME = bool(GENOMES)
# The annotation tools read plain FASTA, so a gzipped protein input is first
# decompressed into the genes directory (rule decompress_proteins).
DECOMPRESSED_PROTEINS = "input_proteins.faa"


def is_gzipped(path):
    return str(path).lower().endswith((".gz", ".gzip"))


RUN_GENOME = "{genome}" if MULTI_GENOME else None


def run_output(name):
    return str(output_path(OUTDIR, name, genome=RUN_GENOME))


def combined_output(name):
    return str(output_path(OUTDIR, name))


if MULTI_GENOME:
    PREDICT_GENES = config.get("input_type") == "genome"
    GENOME_FASTA = (lambda wildcards: GENOMES[wildcards.genome]) if PREDICT_GENES else None
    SOURCE_PROTEINS = None if PREDICT_GENES else (lambda wildcards: GENOMES[wildcards.genome])
    GZIPPED_GENOMES = [] if PREDICT_GENES else [name for name, fasta in GENOMES.items() if is_gzipped(fasta)]

    def genome_proteins(wildcards):
        if wildcards.genome in GZIPPED_GENOMES:
            return str(output_path(OUTDIR, DECOMPRESSED_PROTEINS, genome=wildcards.genome))
        return GENOMES[wildcards.genome]

    PROTEIN_FASTA = run_output("prodigal_proteins.faa") if PREDICT_GENES else genome_proteins
    wildcard_constraints:
        genome="|".join(re.escape(name) for name in GENOMES)
else:
    GENOME_FASTA = (str(Path(config["genome_fasta"]).expanduser().resolve())
                    if config.get("genome_fasta") else None)
    PREDICT_GENES = bool(GENOME_FASTA)
    SOURCE_PROTEINS = None if PREDICT_GENES else str(Path(config["protein_fasta"]).expanduser().resolve())
    GZIPPED_GENOMES = [] if PREDICT_GENES or not is_gzipped(SOURCE_PROTEINS) else [None]
    if PREDICT_GENES:
        PROTEIN_FASTA = run_output("prodigal_proteins.faa")
    elif GZIPPED_GENOMES:
        PROTEIN_FASTA = run_output(DECOMPRESSED_PROTEINS)
    else:
        PROTEIN_FASTA = SOURCE_PROTEINS
SELECTED_DBS = set(config.get("databases", ["kofam"]))
ADD_PATHWAYS = str(config.get("add_pathways", "false")).lower() in ("true", "1", "yes")
ADD_SPECIALISATIONS = str(config.get("add_specialisations", "false")).lower() in ("true", "1", "yes")
ADD_REPORT = str(config.get("add_report", "false")).lower() in ("true", "1", "yes")
ADD_GENOME_PLOT = str(config.get("add_genome_plot", "false")).lower() in ("true", "1", "yes")
KEEP_TOOL_OUTPUTS = str(config.get("keep_tool_outputs", "false")).lower() in ("true", "1", "yes")


def tool_output(path):
    """Mark upstream tool outputs temporary unless `--keep-tool-outputs` is set."""
    return path if KEEP_TOOL_OUTPUTS else temp(path)


def stage_output(path):
    """Mark per-genome consensus/metabolism intermediates temporary in multi-genome runs."""
    return temp(path) if MULTI_GENOME else path


def per_genome(paths):
    """Concrete target paths: each RUN_DIR pattern once per genome (or as is for one genome)."""
    if not MULTI_GENOME:
        return list(paths)
    return [path.format(genome=name) for path in paths for name in GENOMES]


targets = []
supplementary_targets = []

if GZIPPED_GENOMES:
    include: "rules/decompress_proteins.smk"

if PREDICT_GENES:
    include: "rules/predict_genes.smk"
    supplementary_targets.extend([
        run_output("prodigal_proteins.faa"),
        run_output("prodigal_genes.fna"),
        run_output("prodigal_genes.gff"),
    ])

if "dbcan" in SELECTED_DBS:
    DBCAN_DIR = str(DB_DIR / "dbcan")
    targets.append(run_output("dbcan_overview.tsv"))
    include: "rules/annotate_dbcan.smk"
    supplementary_targets.extend(DBCAN_RAW_OUTPUTS)

if "kofam" in SELECTED_DBS:
    KOFAM_DIR = str(DB_DIR / "kofam")
    targets.append(run_output("kofam_annotations.tsv"))
    include: "rules/annotate_kofam.smk"

if "deepkoala" in SELECTED_DBS:
    DEEPKOALA_DIR = str(DB_DIR / "deepkoala")
    targets.append(run_output("deepkoala_annotations.tsv"))
    include: "rules/annotate_deepkoala.smk"

if "eggnog" in SELECTED_DBS:
    EGGNOG_DIR = str(DB_DIR / "eggnog")
    targets.append(run_output("eggnog_annotations.tsv"))
    include: "rules/annotate_eggnog.smk"

if targets:
    include: "rules/integrate_annotations.smk"
    if ADD_PATHWAYS:
        include: "rules/annotate_pathways.smk"
    kept_tool_targets = list(targets) if KEEP_TOOL_OUTPUTS else []
    if ADD_SPECIALISATIONS:
        if "dbcan" not in SELECTED_DBS:
            raise ValueError("add_specialisations requires dbcan in databases (CAZy substrate evidence)")
        GRAFTM_DIR = str(DB_DIR / "graftm")
        include: "rules/annotate_graftm.smk"
        include: "rules/specialise_genomes.smk"
        if KEEP_TOOL_OUTPUTS:
            if MULTI_GENOME:
                kept_tool_targets.append(run_output("kolach_graftm_markers.tsv"))
            kept_tool_targets.append(run_output("kolach_graftm_markers.tsv.log"))
    all_targets = per_genome(supplementary_targets + kept_tool_targets)
    if MULTI_GENOME:
        include: "rules/combine_genomes.smk"
        all_targets += COMBINED_FILES
    else:
        all_targets += [run_output("kolach_annotations.tsv"), run_output("kolach_evidence.tsv")]
        if ADD_SPECIALISATIONS:
            all_targets += [run_output("kolach_graftm_markers.tsv"),
                            *(run_output(filename) for filename in SPECIALISATION_FILES)]
    SUMMARY_INPUTS = [combined_output("kolach_annotations.tsv")]
    if ADD_SPECIALISATIONS:
        SUMMARY_INPUTS += [
            combined_output("kolach_kegg_modules.tsv"),
            combined_output("kolach_metabolic_pathways.tsv"),
            combined_output("kolach_cazy_substrates.tsv"),
        ]
    SUMMARY_METADATA = config.get("metadata", None)
    if SUMMARY_METADATA not in (None, "", "None"):
        SUMMARY_INPUTS.append(str(Path(SUMMARY_METADATA).expanduser().resolve()))
    all_targets.append(combined_output(GENOME_SUMMARY))

    localrules: summarize_genomes

    rule summarize_genomes:
        input:
            SUMMARY_INPUTS
        output:
            combined_output(GENOME_SUMMARY)
        params:
            include_specialisations=ADD_SPECIALISATIONS,
            genome_id=config.get("genome_id") or (
                genome_name(config.get("genome_fasta") or config["protein_fasta"]) if not MULTI_GENOME else None
            ),
            genome_order=list(GENOMES) if MULTI_GENOME else None,
            metadata=SUMMARY_METADATA,
        run:
            write_genome_summary(
                OUTDIR,
                output[0],
                include_specialisations=params.include_specialisations,
                genome_id=params.genome_id,
                genome_order=params.genome_order,
                metadata_path=params.metadata,
            )

    if ADD_REPORT:
        include: "rules/build_report.smk"
        all_targets.append(combined_output(REPORT_FILE))
    if ADD_GENOME_PLOT:
        if not PREDICT_GENES:
            raise ValueError(
                "add_genome_plot requires nucleotide genome inputs (--genome-fasta or a genome_fasta --genome-sheet); "
                "for protein inputs, run `kolach plot-genome -a <output-dir> -F <genes.gff> [-c <contigs.fna>]` "
                "after annotate."
            )
        include: "rules/build_genome_plot.smk"
        all_targets.append(combined_output(GENOME_PLOT_FILE))
else:
    all_targets = []

localrules: all

rule all:
    default_target: True
    input:
        all_targets
