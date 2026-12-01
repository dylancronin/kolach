"""Paths for the files produced by an annotation run."""

from pathlib import Path

ANNOTATIONS = "kolach_annotations.tsv"
CONSENSUS = "annotations/consensus"
SPECIALISATIONS = "metabolism/specialisations"

_PATHS = {
    ANNOTATIONS: f"{CONSENSUS}/{ANNOTATIONS}",
    "kolach_evidence.tsv": f"{CONSENSUS}/kolach_evidence.tsv",
    "kolach_gene_genome_map.tsv": f"{CONSENSUS}/kolach_gene_genome_map.tsv",
    ".kolach_annotations_raw.tsv": f"{CONSENSUS}/.kolach_annotations_raw.tsv",
    "kofam_annotations.tsv": "annotations/kofam_annotations.tsv",
    "deepkoala_annotations.tsv": "annotations/deepkoala_annotations.tsv",
    "eggnog_annotations.tsv": "annotations/eggnog_annotations.tsv",
    "dbcan_overview.tsv": "annotations/dbcan_overview.tsv",
    ".dbcan_evidence.tsv": "annotations/.dbcan_evidence.tsv",
    "dbcan_evidence.tsv": "annotations/dbcan_evidence.tsv",
    "dbcan_metadata.json": "annotations/dbcan_metadata.json",
    "kolach_graftm_markers.tsv": "annotations/graftm/kolach_graftm_markers.tsv",
    "kolach_graftm_markers.tsv.log": "annotations/graftm/kolach_graftm_markers.tsv.log",
    "kolach_metabolic_pathways.tsv": "metabolism/kolach_metabolic_pathways.tsv",
    "kolach_cazy_substrates.tsv": "metabolism/kolach_cazy_substrates.tsv",
    "kolach_kegg_modules.tsv": "metabolism/kegg/kolach_kegg_modules.tsv",
    "kolach_kegg_module_matrix.tsv": "metabolism/kegg/kolach_kegg_module_matrix.tsv",
    "kolach_specialisations.tsv": f"{SPECIALISATIONS}/kolach_specialisations.tsv",
    "kolach_specialisation_assessment.tsv": f"{SPECIALISATIONS}/kolach_specialisation_assessment.tsv",
    "kolach_specialisation_metadata.json": f"{SPECIALISATIONS}/kolach_specialisation_metadata.json",
    "kolach_product_refined.tsv": f"{SPECIALISATIONS}/kolach_product_refined.tsv",
    "prodigal_proteins.faa": "prodigal/proteins.faa",
    "prodigal_genes.fna": "prodigal/genes.fna",
    "prodigal_genes.gff": "prodigal/genes.gff",
}


def output_path(directory, name: str, *, organized: bool = True) -> Path:
    """Path for a newly written artifact named by its historical filename."""
    if not organized:
        return Path(directory) / name
    relative = f"annotations/{name}" if name.startswith("dbcan/") else _PATHS.get(name, name)
    return Path(directory) / relative


def read_path(directory, name: str) -> Path:
    """Use the organized run when present, otherwise read a flat run."""
    organized = output_path(directory, name)
    legacy = Path(directory) / name
    if output_path(directory, ANNOTATIONS).is_file() or (not legacy.is_file() and organized.is_file()):
        return organized
    return legacy


def annotation_directory(annotation_table) -> Path:
    """Run directory for a flat or organized consensus annotation table."""
    parent = Path(annotation_table).parent
    if parent.parts[-2:] == tuple(CONSENSUS.split("/")):
        return parent.parents[1]
    return parent
