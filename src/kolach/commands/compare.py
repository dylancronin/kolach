from kolach.run.config import KOLACH_DB_ENV


def run(parser, args):
    from kolach.analysis.compare import compare_groups, resolve_compare_inputs

    if not args.annotation_table and not args.annotation_dir:
        parser.error("provide --annotation-table or --annotation-dir")
    if args.groups and (args.metadata or args.group_column):
        parser.error("provide either --groups or --metadata with --group-column, not both")
    if not args.groups and not (args.metadata and args.group_column):
        parser.error("provide either --groups or both --metadata and --group-column")
    if "pathway" in args.features and not args.database_dir:
        parser.error(
            f"--features pathway requires --database-dir (or set the {KOLACH_DB_ENV} environment variable)"
        )
    try:
        annotation_table, metabolic_pathways, modules_table, cazy_substrates_table = resolve_compare_inputs(
            annotation_dir=args.annotation_dir,
            annotation_table=args.annotation_table,
            features=args.features,
            metabolic_pathways=args.metabolic_pathways_table,
            modules_table=args.modules_table,
            cazy_substrates_table=args.cazy_substrates_table,
        )
    except (ValueError, OSError) as error:
        parser.exit(1, f"kolach compare: error: {error}\n")
    if "specialisation" in args.features and not metabolic_pathways:
        parser.error("--features specialisation requires --metabolic-pathways-table (or a run with "
                     "metabolism/kolach_metabolic_pathways.tsv in --annotation-dir)")
    if "module" in args.features and not modules_table:
        parser.error("--features module requires --modules-table (or a run with "
                     "metabolism/kolach_kegg_modules.tsv in --annotation-dir)")
    if "cazy-substrate" in args.features and not cazy_substrates_table:
        parser.error("--features cazy-substrate requires --cazy-substrates-table (or a run with "
                     "metabolism/kolach_cazy_substrates.tsv in --annotation-dir)")
    try:
        compare_groups(
            annotation_table, args.groups, args.output_dir,
            features=args.features,
            genome_column=args.genome_column, ko_column=args.ko_column,
            database_dir=args.database_dir, metabolic_pathways=metabolic_pathways,
            modules_table=modules_table, cazy_substrates_table=cazy_substrates_table,
            metadata_file=args.metadata, group_column=args.group_column,
            include_ungrouped=args.include_ungrouped, qlambda=args.qlambda,
        )
    except (ValueError, OSError) as error:
        parser.exit(1, f"kolach compare: error: {error}\n")
