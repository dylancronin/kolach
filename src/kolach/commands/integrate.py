def run(parser, args):
    from kolach.analysis.integrate import integrate_annotations

    integrate_annotations(
        protein_fasta=args.protein_fasta,
        kofam_tsv=args.kofam_table,
        deepkoala_tsv=args.deepkoala_table,
        eggnog_tsv=args.eggnog_table,
        dbcan_tsv=args.dbcan_table,
        output_tsv=args.output_file,
        evidence_tsv=args.evidence_file,
        database_dir=args.database_dir,
        eggnog_min_bitscore=args.eggnog_min_bitscore,
        eggnog_max_evalue=args.eggnog_max_evalue,
        eggnog_filter_multi=args.eggnog_filter_multi,
        conflict_strategy=args.conflict_strategy,
        heuristic_bitscore_fraction=args.heuristic_bitscore_fraction,
        heuristic_e_value=args.heuristic_e_value,
    )

    if args.add_pathways:
        from kolach.kegg.pathways import annotate_pathways

        try:
            annotate_pathways(
                annotation_table=args.output_file,
                output_tsv=args.output_file,
                database_dir=args.database_dir,
            )
        except (ValueError, OSError) as error:
            parser.exit(1, f"kolach integrate: error: {error}\n")
