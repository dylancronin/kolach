from kolach.run.genomes import GENE_MAP_FILE, GENE_TABLES, GENOME_TABLES, combine_genomes

# Light step: runs in the controller job under --executor slurm.
localrules: combine_genomes

# Tables of every genome's own run, concatenated in genome order. Only these
# copies have <genome>__<gene> IDs; genomes/<name>/ is left as a solo run writes it.
COMBINED_TABLES = list(GENE_TABLES)
if ADD_SPECIALISATIONS:
    COMBINED_TABLES += [name for name in GENOME_TABLES if name in SPECIALISATION_FILES]
COMBINED_FILES = [combined_output(name) for name in [*COMBINED_TABLES, GENE_MAP_FILE]]

rule combine_genomes:
    input:
        tables=per_genome([run_output(name) for name in COMBINED_TABLES])
    output:
        COMBINED_FILES
    params:
        # Genome names are part of every combined gene ID.
        names=list(GENOMES)
    run:
        combine_genomes(params.names, [f"{OUTDIR}/genomes/{name}" for name in params.names], OUTDIR,
                        COMBINED_TABLES, organized=True)
