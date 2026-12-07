from kolach.run.genomes import GENE_TABLES, GENOME_TABLES, MARKERS_TABLE, combine_genomes
from kolach.run.layout import PER_GENOME_DIR

# Light step: runs in the controller job under --executor slurm.
localrules: combine_genomes

# Tables of every genome's own run, concatenated in genome order. Combined gene
# tables carry <genome>__<gene> IDs alongside embedded genome and source_gene_id
# columns; per-genome intermediates under .per_genome/ are temporary.
COMBINED_TABLES = list(GENE_TABLES)
if ADD_SPECIALISATIONS:
    COMBINED_TABLES.append(MARKERS_TABLE)
    COMBINED_TABLES += [name for name in (*GENOME_TABLES, "kolach_specialisation_metadata.json")
                        if name in SPECIALISATION_FILES]
COMBINED_FILES = [combined_output(name) for name in COMBINED_TABLES]

rule combine_genomes:
    input:
        tables=per_genome([run_output(name) for name in COMBINED_TABLES])
    output:
        COMBINED_FILES
    params:
        # Genome names are part of every combined gene ID.
        names=list(GENOMES)
    run:
        combine_genomes(params.names, [f"{OUTDIR}/{PER_GENOME_DIR}/{name}" for name in params.names], OUTDIR,
                        COMBINED_TABLES, organized=True)
