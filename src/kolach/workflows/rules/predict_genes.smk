from kolach.methods.prodigal import predict_genes
from kolach.run.manifest import _package_version

rule predict_genes:
    input:
        genome=GENOME_FASTA
    output:
        proteins=run_output("prodigal_proteins.faa"),
        genes_fna=run_output("prodigal_genes.fna"),
        gff=run_output("prodigal_genes.gff")
    threads:
        int(config.get("threads", 1))
    params:
        predictor=("pyrodigal", _package_version("pyrodigal"))
    # Chunk size and the gene-genome map are read from config here, not given
    # as params: a params change makes Snakemake rerun this rule and so every
    # annotation tool downstream, although neither changes the predicted genes.
    run:
        from kolach.cli import check_gene_genome_map
        from kolach.analysis.integrate import read_fasta_ids

        predict_genes(
            genome_fasta=input.genome,
            protein_fasta=output.proteins,
            gff_output=output.gff,
            fna_output=output.genes_fna,
            threads=threads,
            chunksize=config.get("prodigal_chunksize", None),
        )
        # Validate predicted gene IDs immediately rather than at integration
        # after every annotation tool has run, and check the gene-genome map
        # now that predicted gene IDs exist.
        gene_ids = read_fasta_ids(output.proteins)
        gene_genome_map = config.get("gene_genome_map", None)
        if gene_genome_map not in (None, "", "None"):
            check_gene_genome_map(gene_genome_map, gene_ids)
