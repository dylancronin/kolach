from kolach.run.genomes import genome_name
from kolach.kegg.maps import MAPS_CACHE
from kolach.metabolism.cazy import RULE_SHEETS
from kolach.metabolism.modules import MODULES_CACHE, MODULES_TABLE
from kolach.report.viewer import (
    CAZY_TABLE, DAGRE, LABELS_TABLE, MARKERS_TABLE, PATHWAYS_TABLE, REPORT_FILE, RULES_DIR,
    SPECIALISATION_METADATA, TEMPLATE, build_report,
)

# Light step: runs in the controller job under --executor slurm.
localrules: build_report

# One viewer for the run, reading the combined tables when several genomes are annotated.
REPORT_TABLES = [combined_output("kolach_annotations.tsv"), combined_output("kolach_evidence.tsv")]
REPORT_DATABASES = [str(DB_DIR / MAPS_CACHE)]
REPORT_DATABASES += [str(path) for path in (DB_DIR / "ko00001.json", DB_DIR / MODULES_CACHE) if path.is_file()]
REPORT_RESOURCES = [str(path) for path in (TEMPLATE, DAGRE, RULES_DIR / "reactions.tsv",
                                          RULES_DIR / "pathways.tsv", *RULE_SHEETS.values())]
if ADD_SPECIALISATIONS:
    REPORT_TABLES += [combined_output(name) for name in (MODULES_TABLE, PATHWAYS_TABLE, LABELS_TABLE,
                                                         CAZY_TABLE, SPECIALISATION_METADATA, MARKERS_TABLE)]
if not MULTI_GENOME and config.get("gene_genome_map"):
    REPORT_TABLES.append(str(Path(config["gene_genome_map"]).expanduser().resolve()))
_REPORT_METADATA = config.get("metadata")
_REPORT_METADATA = (str(Path(_REPORT_METADATA).expanduser().resolve())
                    if _REPORT_METADATA not in (None, "", "None") else None)
if _REPORT_METADATA:
    REPORT_TABLES.append(_REPORT_METADATA)

rule build_report:
    input:
        tables=REPORT_TABLES,
        databases=REPORT_DATABASES,
        resources=REPORT_RESOURCES
    output:
        combined_output(REPORT_FILE)
    params:
        database_dir=str(DB_DIR),
        gene_genome_map=(str(Path(config["gene_genome_map"]).expanduser().resolve())
                         if config.get("gene_genome_map") and not MULTI_GENOME else None),
        # One FASTA: the genome --genome-id or the FASTA name gives it (as for specialisation).
        genome_id=None if MULTI_GENOME else str(config.get("genome_id")
                                                or genome_name(config.get("genome_fasta") or config["protein_fasta"])),
        specialisation=ADD_SPECIALISATIONS,
        metadata=_REPORT_METADATA
    run:
        build_report(OUTDIR, params.database_dir, output[0], gene_genome_map=params.gene_genome_map,
                     genome_id=params.genome_id, specialisation=params.specialisation,
                     metadata=params.metadata)
