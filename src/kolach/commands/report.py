from kolach.utils.logging import get_logger

logger = get_logger(__name__)


def run(parser, args):
    from kolach.report.viewer import build_report

    try:
        kwargs = {}
        if args.compare_dir is not None:
            kwargs["compare_dir"] = args.compare_dir
        if args.metadata is not None:
            kwargs["metadata"] = args.metadata
        path = build_report(args.annotation_dir, args.database_dir, args.output_file,
                            genomes=args.genomes,
                            genome_id=args.genome_id, **kwargs)
    except (ValueError, OSError, KeyError) as error:
        parser.exit(1, f"kolach report: error: {error}\n")
    logger.info("Wrote pathway viewer to %s", path)
