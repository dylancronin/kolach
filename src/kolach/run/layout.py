"""Step-first paths for the files produced by an annotation run.

Final outputs are grouped one level deep by role:
- `annotations/`: gene-level consensus (`kolach_annotations.tsv`, `kolach_evidence.tsv`)
- `metabolism/`: genome-level calls (specialisations, pathways, KEGG modules, CAZy)
- `visualizations/`: interactive HTML reports (`kolach_pathways.html`, `kolach_genome_plot.html`)
- `genes/`: Prodigal gene predictions when starting from `--genome-fasta`
- `tools/`: optional per-tool outputs (`--keep-tool-outputs`; otherwise Snakemake `temp()`)

In multi-genome runs, per-genome consensus/metabolism intermediates live under a
hidden `.per_genome/<genome>/` directory as Snakemake `temp()` files and are
removed once the combined tables are written.
"""

from pathlib import Path

ANNOTATIONS = "kolach_annotations.tsv"
GENOME_SUMMARY = "kolach_genome_summary.tsv"
ANNOTATIONS_DIR = "annotations"
METABOLISM_DIR = "metabolism"
VISUALIZATIONS_DIR = "visualizations"
GENES_DIR = "genes"
TOOLS_DIR = "tools"
PER_GENOME_DIR = ".per_genome"

# Final output paths for single-genome or combined multi-genome runs.
_SINGLE_STEP_PATHS = {
    ANNOTATIONS: f"{ANNOTATIONS_DIR}/{ANNOTATIONS}",
    "kolach_evidence.tsv": f"{ANNOTATIONS_DIR}/kolach_evidence.tsv",
    GENOME_SUMMARY: f"{ANNOTATIONS_DIR}/{GENOME_SUMMARY}",
    ".kolach_annotations_raw.tsv": f"{ANNOTATIONS_DIR}/.kolach_annotations_raw.tsv",
    "kolach_metabolic_pathways.tsv": f"{METABOLISM_DIR}/kolach_metabolic_pathways.tsv",
    "kolach_cazy_substrates.tsv": f"{METABOLISM_DIR}/kolach_cazy_substrates.tsv",
    "kolach_kegg_modules.tsv": f"{METABOLISM_DIR}/kolach_kegg_modules.tsv",
    "kolach_kegg_module_matrix.tsv": f"{METABOLISM_DIR}/kolach_kegg_module_matrix.tsv",
    "kolach_specialisations.tsv": f"{METABOLISM_DIR}/kolach_specialisations.tsv",
    "kolach_specialisation_assessment.tsv": f"{METABOLISM_DIR}/kolach_specialisation_assessment.tsv",
    "kolach_specialisation_metadata.json": f"{METABOLISM_DIR}/kolach_specialisation_metadata.json",
    "kolach_product_refined.tsv": f"{METABOLISM_DIR}/kolach_product_refined.tsv",
    "kolach_graftm_markers.tsv": f"{METABOLISM_DIR}/kolach_graftm_markers.tsv",
    "kolach_pathways.html": f"{VISUALIZATIONS_DIR}/kolach_pathways.html",
    "kolach_genome_plot.html": f"{VISUALIZATIONS_DIR}/kolach_genome_plot.html",
    "prodigal_proteins.faa": f"{GENES_DIR}/proteins.faa",
    "prodigal_genes.fna": f"{GENES_DIR}/genes.fna",
    "prodigal_genes.gff": f"{GENES_DIR}/genes.gff",
    "input_proteins.faa": f"{GENES_DIR}/.input_proteins.faa",
    "kofam_annotations.tsv": f"{TOOLS_DIR}/kofam/annotations.tsv",
    "deepkoala_annotations.tsv": f"{TOOLS_DIR}/deepkoala/annotations.tsv",
    "eggnog_annotations.tsv": f"{TOOLS_DIR}/eggnog/annotations.tsv",
    "dbcan_overview.tsv": f"{TOOLS_DIR}/dbcan/overview.tsv",
    ".dbcan_evidence.tsv": f"{TOOLS_DIR}/dbcan/.dbcan_evidence.tsv",
    "dbcan_evidence.tsv": f"{TOOLS_DIR}/dbcan/dbcan_evidence.tsv",
    "dbcan_metadata.json": f"{TOOLS_DIR}/dbcan/dbcan_metadata.json",
    "kolach_graftm_markers.tsv.log": f"{METABOLISM_DIR}/kolach_graftm_markers.tsv.log",
}

# Step-first templates for per-genome outputs in a multi-genome run.
_GENOME_STEP_TEMPLATES = {
    "prodigal_proteins.faa": f"{GENES_DIR}/{{genome}}.faa",
    "prodigal_genes.fna": f"{GENES_DIR}/{{genome}}.fna",
    "prodigal_genes.gff": f"{GENES_DIR}/{{genome}}.gff",
    "input_proteins.faa": f"{GENES_DIR}/.{{genome}}.input.faa",
    "kofam_annotations.tsv": f"{TOOLS_DIR}/kofam/{{genome}}.tsv",
    "deepkoala_annotations.tsv": f"{TOOLS_DIR}/deepkoala/{{genome}}.tsv",
    "eggnog_annotations.tsv": f"{TOOLS_DIR}/eggnog/{{genome}}.tsv",
    "dbcan_overview.tsv": f"{TOOLS_DIR}/dbcan/{{genome}}/overview.tsv",
    ".dbcan_evidence.tsv": f"{TOOLS_DIR}/dbcan/{{genome}}/.dbcan_evidence.tsv",
    "dbcan_evidence.tsv": f"{TOOLS_DIR}/dbcan/{{genome}}/dbcan_evidence.tsv",
    "dbcan_metadata.json": f"{TOOLS_DIR}/dbcan/{{genome}}/dbcan_metadata.json",
    "kolach_graftm_markers.tsv": f"{TOOLS_DIR}/graftm/{{genome}}.tsv",
    "kolach_graftm_markers.tsv.log": f"{TOOLS_DIR}/graftm/{{genome}}.tsv.log",
}


def output_path(directory, name: str, *, genome: str | None = None, organized: bool = True) -> Path:
    """Path for a newly written artifact named by its logical filename.

    When `genome` is None, returns the single-genome / combined-run path under
    `directory`. When `genome` is set (a genome name or Snakemake `{genome}`
    wildcard), returns the step-first per-genome path under `directory`.
    """
    base = Path(directory)
    if not organized:
        return base / PER_GENOME_DIR / genome / name if genome else base / name
    if genome is not None:
        if name.startswith("dbcan/"):
            return base / TOOLS_DIR / "dbcan" / genome / name
        if name in _GENOME_STEP_TEMPLATES:
            return base / _GENOME_STEP_TEMPLATES[name].format(genome=genome)
        return base / PER_GENOME_DIR / genome / name
    if name.startswith("dbcan/"):
        return base / TOOLS_DIR / "dbcan" / name
    return base / _SINGLE_STEP_PATHS.get(name, name)


def read_path(directory, name: str, *, genome: str | None = None) -> Path:
    """Locate an artifact in the step-first run layout."""
    base = Path(directory)
    if genome is not None:
        return output_path(base, name, genome=genome)
    # Commands pointed at `<run>/.per_genome/<genome>` resolve both step outputs
    # under `<run>/` and per-genome intermediates under `<run>/.per_genome/<genome>`.
    if base.parent.name == PER_GENOME_DIR:
        return output_path(base.parents[1], name, genome=base.name)
    return output_path(base, name)


def annotation_directory(annotation_table) -> Path:
    """Run directory (or per-genome directory) for a consensus annotation table."""
    parent = Path(annotation_table).parent
    if parent.name == ANNOTATIONS_DIR and parent.parent.name != PER_GENOME_DIR:
        return parent.parent
    return parent
