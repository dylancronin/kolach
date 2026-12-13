def run(parser, args):
    from kolach.kegg.pathways import annotate_pathways

    try:
        annotate_pathways(
            annotation_table=args.annotation_table,
            output_tsv=args.output_file,
            database_dir=args.database_dir,
            ko_col=args.ko_column,
        )
    except (ValueError, OSError) as error:
        parser.exit(1, f"kolach pathway: error: {error}\n")
