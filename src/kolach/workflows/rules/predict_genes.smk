from kolach.methods.prodigal import predict_genes

rule predict_genes:
    input:
        genome=GENOME_FASTA
    output:
        proteins=run_output("prodigal_proteins.faa"),
        genes_fna=run_output("prodigal_genes.fna"),
        gff=run_output("prodigal_genes.gff")
    threads:
        int(config.get("threads", 1))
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
        # Rejects duplicate IDs now (prodigal names bare '>' records
        # Prodigal_Seq_<n> per chunk, which can collide) rather than at
        # integration after every tool has run. Gene IDs only exist now, so the
        # CLI could not check the gene-genome map up front either.
        gene_ids = read_fasta_ids(output.proteins)
        gene_genome_map = config.get("gene_genome_map", None)
        if gene_genome_map not in (None, "", "None"):
            check_gene_genome_map(gene_genome_map, gene_ids)
