"""Validate annotation inputs, run the workflow and record its provenance."""
from pathlib import Path
import sys

from kolach.databases.discovery import downloaded_databases
from kolach.methods.prodigal import validate_gene_prediction_options
from kolach.run.config import annotate_config, annotate_input_spec
from kolach.run.genomes import check_combined_ids
from kolach.run.manifest import RUN_MANIFEST
from kolach.run.workflow import check_kegg_maps_cache, check_kegg_module_cache
from kolach.utils.logging import get_logger

logger = get_logger(__name__)


def validate(parser, args):
    if not (args.add_specialisations or args.add_report or args.add_genome_plot) and args.genome_id:
        parser.error("--genome-id requires --add-specialisations, --add-report, or --add-genome-plot")
    if not args.add_specialisations and (args.include_signature or args.write_matrices):
        parser.error("--include-signature and --write-matrices require --add-specialisations")
    if args.genome_id is not None and not args.genome_id.strip():
        parser.error("--genome-id cannot be empty")
    try:
        args.genomes, args.input_type = annotate_input_spec(args)
    except (OSError, ValueError) as exc:
        parser.error(str(exc))
    if args.input_type == "protein":
        prediction_flags = [flag for flag, used in (("--prodigal-mode", args.prodigal_mode != "meta"),
                                                    ("--translation-table", args.translation_table is not None),
                                                    ("--closed-ends", args.closed_ends)) if used]
        if prediction_flags:
            parser.error(f"{', '.join(prediction_flags)} "
                         f"{'applies' if len(prediction_flags) == 1 else 'apply'} only to gene prediction; "
                         "give nucleotide genomes with --genome-fasta (or a --genome-sheet with genome_fasta)")
    else:
        # Checked once the input is known to be nucleotide, so protein inputs get the error above.
        try:
            validate_gene_prediction_options(args.prodigal_mode, args.translation_table)
        except ValueError as exc:
            parser.error(str(exc))
    if args.add_genome_plot and args.input_type != "genome":
        parser.error(
            "--add-genome-plot requires --genome-fasta (or a --genome-sheet with genome_fasta) because "
            "gene coordinates come from gene prediction; for protein inputs, run "
            f"`kolach plot-genome -a {args.output_dir} -F <genes.gff> [-c <contigs.fna>]` after annotate"
        )
    if len(args.genomes) > 1 and args.genome_id:
        parser.error("--genome-id applies to a single input FASTA; with several, each FASTA is one genome "
                     "and kolach embeds genome and source_gene_id columns")
    if args.databases is None:
        try:
            args.databases = downloaded_databases(args.database_dir, args.deepkoala_release, args.eggnog_mode)
        except OSError as exc:
            parser.error(f"cannot read --database-dir: {exc}")
        if not args.databases:
            parser.error(f"no annotation databases found in {args.database_dir}; run `kolach download` "
                         "or pass --databases")
        logger.info("using downloaded databases: %s", " ".join(args.databases))


def run(parser, args, argv, slurm_args, *, run_workflow, check_annotation_dependencies,
        remove_run_manifest, write_run_manifest):
    from kolach.analysis.integrate import read_fasta_ids

    if args.prodigal_chunksize is not None:
        logger.warning(
            "--prodigal-chunksize is deprecated and ignored (pyrodigal schedules contigs directly)"
        )
    config = annotate_config(args, inputs=(args.genomes, args.input_type))
    try:
        if args.add_specialisations:
            check_kegg_module_cache(args.database_dir)
        if args.add_report:
            check_kegg_maps_cache(args.database_dir)
        check_annotation_dependencies(config["databases"], args.add_specialisations,
                                      genome=(args.input_type == "genome"))
        # Duplicate IDs would only be rejected at the integrate step, after
        # every annotation method has already run.
        gene_ids = {}
        for genome in args.genomes:
            ids = read_fasta_ids(genome["fasta"])
            # An empty single protein FASTA has always been allowed through.
            if not ids and (args.input_type == "genome" or len(args.genomes) > 1):
                kind = "Protein" if args.input_type == "protein" else "Genome"
                raise ValueError(f"{kind} FASTA '{genome['fasta']}' contains no sequences.")
            gene_ids[genome["name"]] = ids
        if len(args.genomes) > 1:
            # Predicted genes are named <contig>_<n>, so contig IDs that collide
            # once prefixed would make colliding gene IDs in the combined tables.
            check_combined_ids(gene_ids)
        if args.metadata:
            # Validate now, not in summarize_genomes/specialise_genomes/build_report after every tool has run.
            from kolach.metabolism.specialise import SPECIALISATION_COLUMNS
            from kolach.run.metadata import load_genome_metadata
            from kolach.run.summary import GENOME_SUMMARY_COLUMNS

            reserved = set(GENOME_SUMMARY_COLUMNS)
            if args.add_specialisations:
                reserved |= set(SPECIALISATION_COLUMNS)
            load_genome_metadata(args.metadata, reserved_columns=reserved)
    except (OSError, ImportError, ValueError) as exc:
        parser.exit(1, f"kolach annotate: error: {exc}\n")
    # A manifest left by an earlier run would describe outputs this run replaces.
    manifest = Path(args.output_dir) / RUN_MANIFEST
    if not args.dry_run:
        try:
            remove_run_manifest(manifest)
        except OSError as exc:
            parser.exit(1, f"kolach annotate: error: cannot remove {manifest}: {exc}\n")
    extra = ["-n"] if args.dry_run else ()
    returncode = run_workflow("annotate.smk", config, cores=args.threads, slurm_args=slurm_args,
                              config_dir=Path(args.output_dir) / ".kolach", extra_args=extra,
                              quiet=args.quiet, debug=args.debug)
    if returncode != 0:
        sys.exit(returncode)
    if not args.dry_run:
        from kolach.run.summary import compute_qc_summary, format_qc_summary

        qc_summary = None
        try:
            qc_summary = compute_qc_summary(args.output_dir, include_specialisations=args.add_specialisations)
        except (OSError, ValueError) as exc:
            logger.warning("could not compute QC summary: %s", exc)
        try:
            write_run_manifest(manifest, config, argv=sys.argv if argv is None else ["kolach", *argv],
                               genomes=args.genomes, input_type=args.input_type,
                               qc_summary=qc_summary)
        except (OSError, ValueError) as exc:
            # The annotations are complete; a failed manifest must not hide that.
            logger.warning("could not write %s: %s", manifest, exc)
        else:
            logger.info("Wrote run manifest to %s", manifest)
        if qc_summary is not None:
            # One record per line, so every line carries the log prefix.
            for line in format_qc_summary(qc_summary).splitlines():
                logger.info("%s", line)
