from pathlib import Path

from kolach.run.config import resolve_database_dir
from kolach.run.directory import RunDirectory
from kolach.run.genomes import MARKERS_TABLE
from kolach.utils.logging import get_logger

logger = get_logger(__name__)


def run(parser, args):
    from kolach.metabolism.specialise import specialise

    directory = Path(args.annotation_dir)
    source = RunDirectory(directory)
    annotations = source.annotations
    markers = source.path(MARKERS_TABLE)
    if Path(args.output_dir).resolve() == directory.resolve():
        parser.error("--output-dir must differ from --annotation-dir")
    try:
        for path in (annotations, markers):
            if not path.is_file():
                raise FileNotFoundError(f"{path} not found; run `kolach annotate --add-specialisations` first")
        genome_id, genome_column = args.genome_id, None
        source.discover(MARKERS_TABLE)
        recorded = source.metadata
        recorded_modules = recorded.get("kegg_modules") or {}
        database_dir = args.database_dir or None
        recorded_cache = recorded_modules.get("path")
        if database_dir is None and not (recorded_cache and Path(recorded_cache).is_file()):
            # No usable recorded cache: fall back to $KOLACH_DB (if unset, a
            # missing recorded cache still fails with its own message).
            database_dir = resolve_database_dir(None)
        if genome_id is None:
            # Reuse the grouping the annotate run recorded.
            genome_id = recorded.get("genome_id")
            genome_column = recorded.get("genome_column")
            if genome_id is None and genome_column is None:
                # A multi-genome run's combined table names each gene's genome.
                with annotations.open(encoding="utf-8") as handle:
                    if "genome" in handle.readline().rstrip("\r\n").split("\t"):
                        genome_column = "genome"
            if genome_id is None and genome_column is None:
                raise ValueError("No recorded genome; give --genome-id")
        paths = specialise(
            annotations, args.output_dir,
            genome_id=genome_id, genome_column=genome_column,
            markers=markers, cazy_from_dbcan=True,
            reaction_threshold=args.reaction_threshold, ko_threshold=args.ko_threshold,
            reactions_file=args.reactions_file, pathways_file=args.pathways_file,
            graftm_bundle=recorded.get("graftm_bundle"),
            database_dir=database_dir,
            # Keep the annotate run's module options unless asked for more.
            include_signature=args.include_signature or bool(recorded_modules.get("include_signature")),
            write_matrices=args.write_matrices or bool(recorded_modules.get("write_matrices")),
            metadata_path=args.metadata,
        )
    except (ValueError, OSError, KeyError) as error:
        parser.exit(1, f"kolach specialise: error: {error}\n")
    logger.info("Wrote specialisations to %s", paths["specialisations"])
