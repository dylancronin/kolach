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
        predictor=("pyrodigal", _package_version("pyrodigal")),
        mode=str(config.get("prodigal_mode", "meta")),
        translation_table=config.get("translation_table", None),
        closed_ends=str(config.get("closed_ends", "false")).lower() in ("true", "1", "yes"),
    # Chunk size is read from config here, not given as a param: a params change
    # makes Snakemake rerun this rule and so every annotation tool downstream,
    # although it does not change the predicted genes.
    run:
        from kolach.analysis.integrate import read_fasta_ids

        predict_genes(
            genome_fasta=input.genome,
            protein_fasta=output.proteins,
            gff_output=output.gff,
            fna_output=output.genes_fna,
            threads=threads,
            chunksize=config.get("prodigal_chunksize", None),
            mode=params.mode,
            translation_table=params.translation_table,
            closed_ends=params.closed_ends,
        )
        # Validate predicted gene IDs (duplicates) immediately rather than at
        # integration after every annotation tool has run.
        read_fasta_ids(output.proteins)
