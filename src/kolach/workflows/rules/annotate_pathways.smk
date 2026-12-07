from kolach.kegg.pathways import annotate_pathways

# Light step: runs in the controller job under --executor slurm.
localrules: annotate_pathways

rule annotate_pathways:
    input:
        tsv=run_output(".kolach_annotations_raw.tsv"),
        # The KEGG hierarchy is an input so a refreshed ko00001.json reruns this
        # step; when it is missing, annotate_pathways downloads it.
        hierarchy=[str(DB_DIR / "ko00001.json")] if (DB_DIR / "ko00001.json").is_file() else []
    output:
        tsv=stage_output(run_output("kolach_annotations.tsv"))
    run:
        annotate_pathways(
            annotation_table=input.tsv,
            output_tsv=output.tsv,
            database_dir=config["database_dir"],
            ko_col=config.get("ko_column", "accepted_ko"),
        )
