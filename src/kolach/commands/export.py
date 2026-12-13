from kolach.utils.logging import get_logger

logger = get_logger(__name__)


def run(parser, args):
    from kolach.analysis.export import export_annotations

    if not args.annotation_dir and not args.annotation_table:
        parser.error("provide --annotation-dir or --annotation-table")
    try:
        written = export_annotations(
            args.output_dir,
            annotation_dir=args.annotation_dir,
            annotation_table=args.annotation_table,
            formats=args.formats,
            include_alternatives=args.include_alternatives,
            gff=args.gff,
            protein_fasta=args.protein_fasta,
            contigs=args.contigs,
            genomes=args.genomes,
            anvio_gene_map=args.anvio_gene_map,
        )
    except (ValueError, OSError, KeyError) as error:
        parser.exit(1, f"kolach export: error: {error}\n")
    count = sum(len(paths) for paths in written.values())
    logger.info("Exported %d file(s) to %s", count, args.output_dir)
