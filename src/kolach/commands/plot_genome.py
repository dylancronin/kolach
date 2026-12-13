from kolach.utils.logging import get_logger

logger = get_logger(__name__)


def run(parser, args):
    from kolach.report.viewer import build_genome_plot

    try:
        kwargs = {}
        if args.metadata is not None:
            kwargs["metadata"] = args.metadata
        path = build_genome_plot(args.annotation_dir, args.database_dir, args.output_file,
                                 genomes=args.genomes,
                                 genome_id=args.genome_id, gffs=args.gff, contigs=args.contigs, **kwargs)
    except (ValueError, OSError, KeyError) as error:
        parser.exit(1, f"kolach plot-genome: error: {error}\n")
    logger.info("Wrote genome plot to %s", path)
