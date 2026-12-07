from kolach.metabolism.specialise import specialise
from kolach.metabolism.evaluate import DATA_DIR
from kolach.metabolism.modules import MODULES_CACHE, MODULES_MATRIX, MODULES_TABLE
from kolach.run.layout import annotation_directory

INCLUDE_SIGNATURE = str(config.get("include_signature", False)).lower() in ("true", "1", "yes")
WRITE_MATRICES = str(config.get("write_matrices", False)).lower() in ("true", "1", "yes")

SPECIALISATION_FILES = [
    "kolach_product_refined.tsv", "kolach_specialisations.tsv",
    "kolach_metabolic_pathways.tsv", "kolach_specialisation_assessment.tsv",
    "kolach_specialisation_metadata.json", "kolach_cazy_substrates.tsv", MODULES_TABLE,
]
if WRITE_MATRICES:
    SPECIALISATION_FILES.append(MODULES_MATRIX)
# With several genomes the CLI rejects a map: each genome is its own run.
GENE_GENOME_MAP = (str(Path(config["gene_genome_map"]).expanduser().resolve())
                   if config.get("gene_genome_map") and not MULTI_GENOME else None)
# Rule data are inputs so edits to bundled definitions trigger a rerun.
SPECIALISATION_RULES = sorted(str(path) for path in DATA_DIR.rglob("*") if path.is_file())
GENOME_ID = config.get("genome_id")
# The CLI passes a JSON config file, so string IDs such as '001' stay strings.
if GENOME_ID is not None:
    GENOME_ID = str(GENOME_ID)
_RAW_METADATA = config.get("metadata")
METADATA_PATH = (str(Path(_RAW_METADATA).expanduser().resolve())
                 if _RAW_METADATA not in (None, "", "None") else None)

# Light step: runs in the controller job under --executor slurm.
localrules: specialise_genomes

rule specialise_genomes:
    input:
        annotations=run_output("kolach_annotations.tsv"),
        markers=run_output("kolach_graftm_markers.tsv"),
        genome_map=[GENE_GENOME_MAP] if GENE_GENOME_MAP else [],
        metadata=[METADATA_PATH] if METADATA_PATH else [],
        graftm_manifest=f"{GRAFTM_DIR}/manifest.json",
        kegg_modules=str(DB_DIR / MODULES_CACHE),
        rules=SPECIALISATION_RULES
    output:
        [stage_output(run_output(filename)) for filename in SPECIALISATION_FILES]
    params:
        # Config used only inside run is invisible to Snakemake's change tracking.
        # Several genomes: each genome's run is specialised on its own, as that genome.
        genome_id=(lambda wildcards: wildcards.genome) if MULTI_GENOME else GENOME_ID,
        genome_map=GENE_GENOME_MAP,
        metadata_path=METADATA_PATH,
        database_dir=str(DB_DIR),
        include_signature=INCLUDE_SIGNATURE,
        write_matrices=WRITE_MATRICES
    run:
        specialise(
            input.annotations, annotation_directory(input.annotations),
            organized=not MULTI_GENOME,
            genome_id=params.genome_id,
            gene_genome_map=params.genome_map,
            markers=input.markers,
            cazy_from_dbcan=True,
            graftm_manifest=input.graftm_manifest,
            database_dir=params.database_dir,
            include_signature=params.include_signature,
            write_matrices=params.write_matrices,
            metadata_path=params.metadata_path,
        )
