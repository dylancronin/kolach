from kolach.run.genomes import genome_name
from kolach.metabolism.cazy import RULE_SHEETS
from kolach.report.viewer import (
    CAZY_TABLE, DAGRE, GENOME_PLOT_FILE, LABELS_TABLE, MARKERS_TABLE, PATHWAYS_TABLE, RULES_DIR,
    SPECIALISATION_METADATA, TEMPLATE, build_genome_plot,
)

# Light step: runs in the controller job under --executor slurm.
localrules: build_genome_plot

PLOT_TABLES = [combined_output("kolach_annotations.tsv")]
PLOT_DATABASES = [str(DB_DIR / "ko00001.json")] if (DB_DIR / "ko00001.json").is_file() else []
PLOT_RESOURCES = [str(path) for path in (TEMPLATE, DAGRE, RULES_DIR / "reactions.tsv",
                                         RULES_DIR / "pathways.tsv", *RULE_SHEETS.values())]
if ADD_SPECIALISATIONS:
    PLOT_TABLES += [combined_output(name) for name in (PATHWAYS_TABLE, LABELS_TABLE, CAZY_TABLE,
                                                       SPECIALISATION_METADATA, MARKERS_TABLE)]
def _opt_path(value):
    if value in (None, "", "None"):
        return None
    return str(Path(value).expanduser().resolve())


PLOT_GENE_GENOME_MAP = None if MULTI_GENOME else _opt_path(config.get("gene_genome_map"))
PLOT_METADATA = _opt_path(config.get("metadata"))

if PLOT_GENE_GENOME_MAP:
    PLOT_TABLES.append(PLOT_GENE_GENOME_MAP)
if PLOT_METADATA:
    PLOT_TABLES.append(PLOT_METADATA)

PLOT_GFFS = per_genome([run_output("prodigal_genes.gff")])
PLOT_CONTIGS = list(GENOMES.values()) if MULTI_GENOME else [GENOME_FASTA]

rule build_genome_plot:
    input:
        tables=PLOT_TABLES,
        gffs=PLOT_GFFS,
        contigs=PLOT_CONTIGS,
        databases=PLOT_DATABASES,
        resources=PLOT_RESOURCES
    output:
        combined_output(GENOME_PLOT_FILE)
    params:
        database_dir=str(DB_DIR) if (DB_DIR / "ko00001.json").is_file() else None,
        gene_genome_map=PLOT_GENE_GENOME_MAP,
        genome_id=None if MULTI_GENOME else str(config.get("genome_id") or genome_name(config["genome_fasta"])),
        specialisation=ADD_SPECIALISATIONS,
        metadata=PLOT_METADATA
    run:
        kwargs = dict(
            gene_genome_map=params.gene_genome_map,
            genome_id=params.genome_id,
            gffs=list(input.gffs),
            contigs=list(input.contigs),
            specialisation=params.specialisation,
        )
        if params.metadata:
            kwargs["metadata"] = params.metadata
        build_genome_plot(OUTDIR, params.database_dir, output[0], **kwargs)
