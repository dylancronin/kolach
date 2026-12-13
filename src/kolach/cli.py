import argparse
import json
import math
import os
from pathlib import Path
import re
import sys

from kolach import package_version
from kolach.methods.prodigal import (
    PRODIGAL_MODES, PRODIGAL_TRANSLATION_TABLES, validate_gene_prediction_options,
)
from kolach.run.genomes import (  # noqa: F401 (FASTA_SUFFIXES and genome_name are re-exported)
    FASTA_SUFFIXES, check_combined_ids, expand_inputs, genome_name, load_genome_sheet, name_genomes,
)
from kolach.run.layout import ANNOTATIONS, read_path
from kolach.run.manifest import RUN_MANIFEST, remove_run_manifest, write_run_manifest
from kolach.run.workflow import (  # noqa: F401 (re-exported for callers and tests)
    DEFAULT_SLURM_JOBS,
    SLURM_PROFILE,
    check_annotation_dependencies,
    check_kegg_maps_cache,
    check_kegg_module_cache,
    check_slurm_extra,
    load_profile,
    profile_default_resources,
    run_controller,
    run_workflow,
    slurm_arguments,
)
from kolach.utils.logging import configure_logging, get_logger

logger = get_logger(__name__)

KOLACH_DB_ENV = "KOLACH_DB"
ANNOTATE_DATABASES = ("kofam", "eggnog", "deepkoala", "dbcan")
EXPORT_FORMATS = ("gff3", "genbank", "anvio", "kegg-mapper", "fasta")


def resolve_database_dir(database_dir: str | None) -> str | None:
    """Return an explicit --database-dir or fall back to the KOLACH_DB environment variable."""
    if database_dir:
        return database_dir
    env_value = os.environ.get(KOLACH_DB_ENV, "").strip()
    if env_value:
        logger.debug("Using database directory from %s: %s", KOLACH_DB_ENV, env_value)
    return env_value or None


def positive_float(value: str) -> float:
    try:
        val = float(value)
    except ValueError:
        raise argparse.ArgumentTypeError(f"Invalid float value: '{value}'")
    if not math.isfinite(val) or val <= 0:
        raise argparse.ArgumentTypeError(f"Value must be positive (> 0), got {value}")
    return val


def nonnegative_float(value: str) -> float:
    try:
        val = float(value)
    except ValueError:
        raise argparse.ArgumentTypeError(f"Invalid float value: '{value}'")
    if not math.isfinite(val) or val < 0:
        raise argparse.ArgumentTypeError(f"Value must be finite and nonnegative, got {value}")
    return val


def fraction(value: str) -> float:
    val = nonnegative_float(value)
    if val > 1:
        raise argparse.ArgumentTypeError(f"Value must be within [0, 1], got {value}")
    return val


def positive_int(value: str) -> int:
    try:
        val = int(value)
    except ValueError:
        raise argparse.ArgumentTypeError(f"Invalid integer value: '{value}'")
    if val <= 0:
        raise argparse.ArgumentTypeError(f"Value must be a positive integer (> 0), got {value}")
    return val


def qlambda_value(value: str) -> float:
    val = nonnegative_float(value)
    if not 0.05 <= val < 1:
        raise argparse.ArgumentTypeError(f"Value must be within [0.05, 1), got {value}")
    return val


def translation_table_value(value: str) -> str | int:
    text = value.strip()
    if text.lower() == "auto":
        return "auto"
    try:
        code = int(text)
    except ValueError:
        raise argparse.ArgumentTypeError(
            f"Invalid translation table '{value}'; expected 'auto' or a valid Prodigal genetic code integer "
            "(e.g. 11, 4, 25)"
        )
    if code not in PRODIGAL_TRANSLATION_TABLES:
        valid = ", ".join(str(t) for t in sorted(PRODIGAL_TRANSLATION_TABLES))
        raise argparse.ArgumentTypeError(f"Unsupported translation table {code}; valid Prodigal codes: {valid}")
    return code


CONFLICT_STRATEGY_HELP = (
    "Consensus conflict strategy for disjoint calls: multiple (default: sets accepted_ko and ko to '-', "
    "records conflicting alternatives in alternative_kos; recommended for downstream pathway tools to avoid "
    "false multifunctional enzyme inference) or priority (selects top method in hierarchy: kofam > eggnog > deepkoala)."
)

MAIN_EPILOG = """\
Examples:
  # Download core databases (set KOLACH_DB to avoid repeating -D)
  export KOLACH_DB=/path/to/kolach-db
  kolach download -d kofam eggnog deepkoala dbcan graftm

  # Annotate nucleotide genomes with specialisations and an interactive report
  kolach annotate -g bins/ -o results -t 16 --add-specialisations --add-report

  # Check environment, databases, and Slurm profile
  kolach check

  # Compare functional enrichment across genome groups
  kolach compare -d results -z metadata.tsv -l habitat -o compare_out -f ko module
"""

DOWNLOAD_EPILOG = """\
Examples:
  # Download KOfam, eggNOG, and DeepKOALA into a database directory
  kolach download -D /path/to/kolach-db -d kofam eggnog deepkoala

  # Download dbCAN and GraftM for metabolic specialisation (using $KOLACH_DB)
  kolach download -d dbcan graftm

  # Refresh KEGG hierarchy, module, and map caches without re-downloading tools
  kolach download -D /path/to/kolach-db --refresh-kegg

  # Submit downloads as parallel Slurm jobs
  kolach download -D /path/to/kolach-db -d kofam eggnog --executor slurm -A MY_ACCOUNT
"""

ANNOTATE_EPILOG = """\
Examples:
  # Annotate a protein FASTA using all databases found in $KOLACH_DB
  kolach annotate -p proteins.faa -o kolach_out -t 8

  # Predict genes with pyrodigal, predict metabolic specialisations, and build reports
  kolach annotate -g genomes/ -D /path/to/kolach-db -o kolach_out -t 16 -S -R -L

  # Submit each heavy step as its own Slurm job (with GPU for DeepKOALA)
  kolach annotate -g genomes/ -D /path/to/kolach-db -o kolach_out \\
      --executor slurm -A MY_ACCOUNT -q cpu -v cuda -Q gpu
"""

INTEGRATE_EPILOG = """\
Examples:
  # Re-integrate existing per-tool tables with custom thresholds
  kolach integrate -p proteins.faa -k kofam.tsv -g eggnog.tsv -K deepkoala.tsv \\
      -o annotations.tsv -D /path/to/kolach-db --add-pathways
"""

COMPARE_EPILOG = """\
Examples:
  # Test KO and KEGG module enrichment using metadata groups
  kolach compare -d kolach_out -z metadata.tsv -l habitat -f ko module -o compare_out

  # Test KEGG pathway enrichment using an anvi'o-style groups TSV
  kolach compare -d kolach_out -g groups.tsv -f pathway -D /path/to/kolach-db -o compare_out
"""

REPORT_EPILOG = """\
Examples:
  # Build an interactive KEGG pathway HTML viewer from a completed annotate run
  kolach report -a kolach_out -D /path/to/kolach-db

  # Overlay functional enrichment results from `kolach compare`
  kolach report -a kolach_out -C compare_out -M metadata.tsv -o pathways.html
"""

EXPORT_EPILOG = """\
Examples:
  # Export KEGG Mapper and annotated GFF3 files from an annotate run
  kolach export -a kolach_out -o exports -f kegg-mapper gff3

  # Export anvi'o functional annotations with a gene-caller ID map
  kolach export -a kolach_out -o exports -f anvio -I anvio_gene_map.tsv
"""

CHECK_EPILOG = """\
Examples:
  # Verify installed tools and GPU availability
  kolach check

  # Also check database completeness and KEGG caches (or set $KOLACH_DB)
  kolach check -D /path/to/kolach-db

  # Emit machine-readable JSON
  kolach check -D /path/to/kolach-db --json
"""


def _add_integration_options(parser, heuristic_note=""):
    """Options shared by `annotate` and `integrate` that control consensus integration."""
    group = parser.add_argument_group("Consensus & pathways")
    group.add_argument(
        "-f", "--heuristic-bitscore-fraction",
        type=fraction,
        default=0.75,
        help=f"Fraction of the KOfam profile threshold used to rescue below-threshold hits{heuristic_note} "
        "(default: 0.75).",
    )
    group.add_argument(
        "-e", "--heuristic-e-value",
        type=nonnegative_float,
        default=1e-5,
        help=f"Maximum E-value for KOfam hit rescue consideration{heuristic_note} (default: 1e-5).",
    )
    group.add_argument(
        "-n", "--eggnog-min-bitscore",
        type=nonnegative_float,
        default=60.0,
        help="Minimum eggNOG bit score to retain KO assignment during integration (default: 60.0).",
    )
    group.add_argument(
        "-E", "--eggnog-max-evalue",
        type=nonnegative_float,
        default=1e-5,
        help="Maximum eggNOG e-value to retain KO assignment during integration (default: 1e-5).",
    )
    group.add_argument(
        "-u", "--eggnog-filter-multi",
        choices=["disambiguate", "none"],
        default="disambiguate",
        help="eggNOG multi-KO filtering strategy: disambiguate against other tools (default) or none.",
    )
    group.add_argument(
        "-c", "--conflict-strategy",
        choices=["multiple", "priority"],
        default="multiple",
        help=CONFLICT_STRATEGY_HELP,
    )
    group.add_argument(
        "-P", "--add-pathways",
        action="store_true",
        default=False,
        help="Annotate accepted KOs with KEGG categories, subcategories, and pathways in the output table.",
    )


def _add_executor_options(parser, gpu=False):
    """Options for running the workflow's heavy steps as separate Slurm jobs."""
    group = parser.add_argument_group(
        "Slurm execution",
        "Run kolach in one small controller job; each heavy step (each tool or download) is submitted "
        "as its own Slurm job so they run in parallel.")
    group.add_argument(
        "-x", "--executor", choices=["local", "slurm"], default="local",
        help="Where workflow steps run: local (default) or slurm (one Slurm job per heavy step).")
    group.add_argument(
        "-A", "--slurm-account",
        help="Slurm account charged for submitted jobs (required with --executor slurm).")
    group.add_argument(
        "-q", "--slurm-partition",
        help="Slurm partition for submitted jobs (default: the cluster default).")
    group.add_argument(
        "-j", "--jobs", type=positive_int, default=None,
        help=f"Maximum number of Slurm jobs queued or running at once (default: {DEFAULT_SLURM_JOBS}).")
    group.add_argument(
        "-y", "--slurm-profile",
        help="Snakemake profile directory with per-step CPUs, memory and walltime, replacing kolach's bundled "
        f"one (copy {SLURM_PROFILE / 'config.yaml'} as a template).")
    if gpu:
        group.add_argument(
            "-Q", "--slurm-gpu-partition",
            help="Partition for the DeepKOALA job when --device cuda (default: --slurm-partition).")


def build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(
        prog="kolach",
        description="Assign KEGG Orthology identifiers to proteins.",
        epilog=MAIN_EPILOG,
        formatter_class=argparse.RawDescriptionHelpFormatter,
    )

    parser.add_argument(
        "-V", "--version",
        action="version",
        version=f"kolach {package_version()}",
    )
    verbosity = parser.add_mutually_exclusive_group()
    verbosity.add_argument(
        "-q", "--quiet",
        action="store_true",
        default=False,
        help="Suppress Kolach progress messages and keep warnings and errors.",
    )
    verbosity.add_argument(
        "-d", "--debug",
        action="store_true",
        default=False,
        help="Enable verbose debug logging on stderr.",
    )

    subparsers = parser.add_subparsers(
        dest="command",
        required=True,
    )

    # ------------------------------------------------------
    # Download subcommand
    # ------------------------------------------------------
    download_parser = subparsers.add_parser(
        "download",
        help="Download databases.",
        epilog=DOWNLOAD_EPILOG,
        formatter_class=argparse.RawDescriptionHelpFormatter,
    )

    download_db = download_parser.add_argument_group("Databases")
    download_db.add_argument(
        "-D", "--database-dir",
        default=None,
        help=f"Directory where databases will be stored (defaults to ${KOLACH_DB_ENV} if set).",
    )
    download_db.add_argument(
        "-d", "--databases",
        nargs="+",
        choices=["eggnog", "kofam", "deepkoala", "dbcan", "graftm"],
        help="Databases to download (required unless --refresh-kegg is given). The KEGG Orthology "
        "hierarchy (ko00001.json), module cache (kegg_modules.json) and map cache (kegg_maps.json) are "
        "fetched alongside them when missing. Specialisation also needs dbcan and graftm.",
    )
    download_db.add_argument(
        "-K", "--refresh-kegg",
        action="store_true",
        help="Re-download ko00001.json, kegg_modules.json and kegg_maps.json even if present, to pick up "
        "KEGG updates (or fetch the map cache for an older database directory). The existing files are kept "
        "if a download fails.",
    )
    download_db.add_argument(
        "-r", "--deepkoala-release",
        type=str,
        default="latest",
        help="DeepKOALA model release date (e.g. 202608 or latest, default: latest). "
        "'latest' is resolved against GenomeNet on each run, so newer releases are downloaded.",
    )
    download_db.add_argument(
        "-M", "--eggnog-mmseqs",
        action="store_true",
        default=False,
        help="Also download and verify the eggNOG MMseqs2 database (requires 'eggnog' in --databases; "
        "for `annotate --eggnog-mode mmseqs`).",
    )

    download_exec = download_parser.add_argument_group("Execution")
    download_exec.add_argument(
        "-n", "--dry-run",
        action="store_true",
        help="Preview the download plan without downloading any files (forwards -n to Snakemake).",
    )

    _add_executor_options(download_parser)

    # ------------------------------------------------------
    # Annotate subcommand
    # ------------------------------------------------------
    annotate_parser = subparsers.add_parser(
        "annotate",
        help="Annotate input proteins (or a nucleotide genome via pyrodigal) with KEGG Orthology identifiers.",
        epilog=ANNOTATE_EPILOG,
        formatter_class=argparse.RawDescriptionHelpFormatter,
    )

    annotate_inputs_group = annotate_parser.add_argument_group("Inputs")
    annotate_input = annotate_inputs_group.add_mutually_exclusive_group(required=True)
    annotate_input.add_argument(
        "-p", "--protein-fasta",
        nargs="+",
        action="extend",
        default=None,
        help="Input protein FASTA file(s), or directories of them. With several FASTAs, each is one genome "
        "named after its file and annotated independently; combined tables under annotations/ and metabolism/ "
        "use <genome>__<gene> IDs with embedded genome and source_gene_id columns.",
    )
    annotate_input.add_argument(
        "-g", "--genome-fasta",
        nargs="+",
        action="extend",
        default=None,
        help="Input nucleotide genome FASTA file(s), or directories of them. Runs pyrodigal on each "
        "genome to predict proteins before annotation; several genomes are handled as for --protein-fasta.",
    )
    annotate_input.add_argument(
        "-Z", "--genome-sheet",
        type=str,
        default=None,
        help="Minimal TSV listing genomes with a 'genome' column plus either 'genome_fasta' or 'protein_fasta'. "
        "Relative FASTA paths are resolved against the sheet's directory; works for single-row and multi-row sheets.",
    )
    annotate_inputs_group.add_argument(
        "-i", "--genome-id",
        help="Genome name of a single input FASTA for specialisation and the report (default: its file name "
        "without extension). Each input FASTA is one genome.",
    )
    annotate_inputs_group.add_argument(
        "-z", "--metadata", default=None,
        help="Optional TSV of per-genome metadata columns to attach to the genome summary, specialisation tables, "
        "and HTML reports.",
    )

    annotate_gene = annotate_parser.add_argument_group("Gene prediction (pyrodigal)")
    annotate_gene.add_argument(
        "-O", "--prodigal-mode",
        choices=list(PRODIGAL_MODES),
        default="meta",
        help="Pyrodigal gene prediction mode for nucleotide genomes: meta (default, metagenomic) or single "
        "(single-genome training).",
    )
    annotate_gene.add_argument(
        "-J", "--translation-table",
        type=translation_table_value,
        default=None,
        help="Genetic code for pyrodigal gene prediction: 'auto' (meta mode default) or a valid Prodigal "
        "translation table integer (e.g. 11, 4, 25).",
    )
    annotate_gene.add_argument(
        "-w", "--closed-ends",
        action="store_true",
        default=False,
        help="Closed ends for pyrodigal gene prediction: do not allow predicted genes to run off contig edges.",
    )
    annotate_gene.add_argument(
        "-C", "--prodigal-chunksize",
        type=positive_int,
        default=None,
        help="Deprecated pprodigal option retained for compatibility. Pyrodigal schedules contigs directly.",
    )

    annotate_db = annotate_parser.add_argument_group("Databases")
    annotate_db.add_argument(
        "-D", "--database-dir",
        type=str,
        default=None,
        help=f"Path to the directory containing databases (defaults to ${KOLACH_DB_ENV} if set).",
    )
    annotate_db.add_argument(
        "-d", "--databases",
        nargs="+",
        choices=list(ANNOTATE_DATABASES),
        default=None,
        help="Databases to use for annotation (default: every one of kofam, eggnog, deepkoala and dbcan "
        "already downloaded in --database-dir).",
    )

    annotate_tools = annotate_parser.add_argument_group("Tool options")
    annotate_tools.add_argument(
        "-H", "--skip-bitscore-heuristic",
        action="store_true",
        help="Skip the 75 percent bitscore relaxation heuristic for KOfam.",
    )
    annotate_tools.add_argument(
        "-F", "--no-hmmer-prefiltering",
        action="store_true",
        help="Disable HMMER e-value prefiltering for large datasets.",
    )
    annotate_tools.add_argument(
        "-m", "--deepkoala-model",
        choices=["full", "frag"],
        default="full",
        help="DeepKOALA model variant (full or frag, default: full).",
    )
    annotate_tools.add_argument(
        "-r", "--deepkoala-release",
        type=str,
        default="latest",
        help="DeepKOALA model release date (e.g. 202608 or latest, default: latest).",
    )
    annotate_tools.add_argument(
        "-v", "--device",
        choices=["auto", "cpu", "cuda"],
        default="auto",
        help="Inference device for deep learning methods (default: auto).",
    )
    annotate_tools.add_argument(
        "-b", "--batch-size",
        type=positive_int,
        default=64,
        help="Batch size for DeepKOALA inference (default: 64).",
    )
    annotate_tools.add_argument(
        "-l", "--detail",
        action=argparse.BooleanOptionalAction,
        default=True,
        help="Include detailed probabilities, thresholds, and marks in DeepKOALA output (default: True).",
    )
    annotate_tools.add_argument(
        "-M", "--eggnog-mode",
        choices=["diamond", "mmseqs"],
        default="diamond",
        help="Search mode for eggNOG-mapper (diamond or mmseqs, default: diamond).",
    )
    annotate_tools.add_argument(
        "-s", "--eggnog-sensmode",
        choices=["default", "fast", "mid-sensitive", "sensitive", "more-sensitive", "very-sensitive", "ultra-sensitive"],
        default=None,
        help="Diamond sensitivity mode for eggNOG-mapper. If unspecified, eggNOG-mapper's default (sensitive, iterative) is used. Selecting 'default' explicitly requests DIAMOND's default sensitivity mode.",
    )
    annotate_tools.add_argument(
        "-T", "--eggnog-temp-dir",
        type=str,
        default=None,
        help="Base directory for eggNOG temporary files and DIAMOND scratch space (default: system temporary directory).",
    )
    annotate_tools.add_argument(
        "-B", "--eggnog-dmnd-block-size",
        type=positive_float,
        default=None,
        help="DIAMOND block size in billions of sequence letters (--dmnd_block_size). If unspecified, upstream automatic tuning based on host RAM is used. Note: host RAM tuning may exceed allocated memory in Slurm jobs.",
    )
    annotate_tools.add_argument(
        "-I", "--eggnog-dmnd-index-chunks",
        type=positive_int,
        default=None,
        help="Number of chunks for processing DIAMOND seed index (--dmnd_index_chunks). If unspecified, upstream automatic tuning is used.",
    )
    annotate_tools.add_argument(
        "-k", "--dbcan-keep-raw",
        action="store_true",
        help="Keep dbCAN native search files and run metadata (default: discard after integration).",
    )

    _add_integration_options(annotate_parser)

    annotate_outputs = annotate_parser.add_argument_group("Outputs & downstream analyses")
    annotate_outputs.add_argument(
        "-o", "--output-dir",
        type=str,
        default="kolach_output",
        help="Directory where output files will be written (default: kolach_output).",
    )
    annotate_outputs.add_argument(
        "-S", "--add-specialisations", action="store_true",
        help="Predict genome-level pathways, KEGG modules, and AnnoGuild guilds. Also runs dbCAN (CAZy substrates) "
        "and GraftM (marker refinement); needs `kolach download --databases dbcan graftm`.")
    annotate_outputs.add_argument(
        "-U", "--include-signature", action="store_true",
        help="Include KEGG signature modules with --add-specialisations.")
    annotate_outputs.add_argument(
        "-W", "--write-matrices", action="store_true",
        help="Write the wide KEGG module matrix with --add-specialisations.")
    annotate_outputs.add_argument(
        "-R", "--add-report", action="store_true",
        help="Write visualizations/kolach_pathways.html, an interactive viewer of every KEGG map coloured by accepted "
        "and alternative KOs, with per-gene evidence (and module completeness with --add-specialisations). "
        "Needs kegg_maps.json from `kolach download`.")
    annotate_outputs.add_argument(
        "-L", "--add-genome-plot", action="store_true",
        help="Write visualizations/kolach_genome_plot.html, an interactive circular genome plot of predicted genes "
        "and metabolic/CAZy features. Requires --genome-fasta.")
    annotate_outputs.add_argument(
        "-K", "--keep-tool-outputs", action="store_true",
        help="Keep per-tool intermediate outputs under tools/ (KOfam, eggNOG, DeepKOALA, dbCAN, GraftM). "
        "By default they are removed once integration and specialisation finish.")

    annotate_exec = annotate_parser.add_argument_group("Execution")
    annotate_exec.add_argument(
        "-t", "--threads",
        type=positive_int,
        default=1,
        help="Number of CPU threads to use (default: 1). With --executor slurm, the CPUs the controller job "
        "uses for light steps (integration, pathways, specialisation); per-tool CPUs come from the Slurm "
        "profile's set-threads (a tool missing from a custom profile falls back to this value).",
    )
    annotate_exec.add_argument(
        "-N", "--dry-run", action="store_true",
        help="Preview the annotation plan without running tools or modifying kolach_run.json "
        "(forwards -n to Snakemake).")

    _add_executor_options(annotate_parser, gpu=True)

    # ------------------------------------------------------
    # Integrate subcommand
    # ------------------------------------------------------
    integrate_parser = subparsers.add_parser(
        "integrate",
        help="Integrate annotation tables into a unified consensus table.",
        epilog=INTEGRATE_EPILOG,
        formatter_class=argparse.RawDescriptionHelpFormatter,
    )

    integrate_inputs = integrate_parser.add_argument_group("Inputs")
    integrate_inputs.add_argument(
        "-p", "--protein-fasta",
        type=str,
        default=None,
        help="Path to the input protein FASTA file (preserves gene order and full gene inventory).",
    )
    integrate_inputs.add_argument(
        "-k", "--kofam-table",
        type=str,
        default=None,
        help="Path to KOfam annotations TSV.",
    )
    integrate_inputs.add_argument(
        "-K", "--deepkoala-table",
        type=str,
        default=None,
        help="Path to DeepKOALA annotations TSV.",
    )
    integrate_inputs.add_argument(
        "-g", "--eggnog-table",
        type=str,
        default=None,
        help="Path to eggNOG annotations TSV.",
    )
    integrate_inputs.add_argument(
        "-d", "--dbcan-table", default=None,
        help="Normalized dbcan_overview.tsv (supplementary evidence, not a KO voter).",
    )
    integrate_inputs.add_argument(
        "-D", "--database-dir",
        type=str,
        default=None,
        help=f"Path to database directory to load KO definitions from ko_list (defaults to ${KOLACH_DB_ENV} if set).",
    )

    integrate_outputs = integrate_parser.add_argument_group("Outputs")
    integrate_outputs.add_argument(
        "-o", "--output-file",
        type=str,
        required=True,
        help="Path for integrated output TSV.",
    )
    integrate_outputs.add_argument(
        "-v", "--evidence-file",
        type=str,
        default=None,
        help="Path for long-form evidence output TSV (default: kolach_evidence.tsv alongside output-file).",
    )

    _add_integration_options(integrate_parser, heuristic_note=", reported in the evidence table")

    # ------------------------------------------------------
    # Pathway subcommand
    # ------------------------------------------------------
    pathway_parser = subparsers.add_parser(
        "pathway",
        help="Annotate KO identifiers in an annotation table with KEGG categories, subcategories, and pathways.",
        formatter_class=argparse.RawDescriptionHelpFormatter,
    )

    pathway_inputs = pathway_parser.add_argument_group("Inputs & databases")
    pathway_inputs.add_argument(
        "-a", "--annotation-table",
        type=str,
        required=True,
        help="Path to the input annotations TSV table (e.g. kolach_annotations.tsv).",
    )
    pathway_inputs.add_argument(
        "-D", "--database-dir",
        type=str,
        default=None,
        help=f"Directory where databases are stored, containing or downloading ko00001.json "
        f"(defaults to ${KOLACH_DB_ENV} if set).",
    )
    pathway_inputs.add_argument(
        "-k", "--ko-column",
        type=str,
        default="accepted_ko",
        help="Column name containing KO identifiers to annotate (default: 'accepted_ko').",
    )

    pathway_outputs = pathway_parser.add_argument_group("Outputs")
    pathway_outputs.add_argument(
        "-o", "--output-file",
        type=str,
        required=True,
        help="Path for output TSV table with KEGG pathway annotations.",
    )

    # ------------------------------------------------------
    # Specialise subcommand
    # ------------------------------------------------------
    # Re-run specialisation on a finished `annotate --add-specialisations` output
    # directory, e.g. with other thresholds. It needs no databases.
    specialise_parser = subparsers.add_parser(
        "specialise",
        help="Re-evaluate pathways, KEGG modules, and AnnoGuild specialisations from a completed annotation run.",
        formatter_class=argparse.RawDescriptionHelpFormatter,
    )
    spec_io = specialise_parser.add_argument_group("Inputs & outputs")
    spec_io.add_argument(
        "-a", "--annotation-dir", required=True,
        help="Output directory of `kolach annotate --add-specialisations` (reads kolach_annotations.tsv "
        "and kolach_graftm_markers.tsv).")
    spec_io.add_argument(
        "-o", "--output-dir", required=True,
        help="Where to write results; must differ from --annotation-dir so the workflow's own reports stay intact.")
    spec_io.add_argument(
        "-i", "--genome-id", help="All annotation rows belong to this genome (default: the genome recorded by the annotate run).")
    spec_io.add_argument(
        "-m", "--metadata", default=None,
        help="Optional TSV of per-genome metadata columns to join into specialisation tables.")
    spec_io.add_argument(
        "-D", "--database-dir", default=None,
        help=f"Directory containing kegg_modules.json (defaults to the recorded cache if it still exists, else ${KOLACH_DB_ENV}).")

    spec_rules = specialise_parser.add_argument_group("Thresholds & rules")
    spec_rules.add_argument(
        "-r", "--reaction-threshold", type=fraction, default=0.7,
        help="Minimum fraction of a route's reactions present (default: 0.7).")
    spec_rules.add_argument(
        "-k", "--ko-threshold", type=fraction, default=0.6,
        help="Minimum KO coverage of the best route (default: 0.6).")
    spec_rules.add_argument(
        "-R", "--reactions-file", help="Custom reaction TSV (pathway, reaction_id, definition).")
    spec_rules.add_argument(
        "-P", "--pathways-file", help="Custom EMERGE refined pathway TSV.")

    spec_modules = specialise_parser.add_argument_group("KEGG modules")
    spec_modules.add_argument(
        "-U", "--include-signature", action="store_true",
        help="Include KEGG signature modules.")
    spec_modules.add_argument(
        "-W", "--write-matrices", action="store_true",
        help="Write the wide KEGG module matrix.")

    # ------------------------------------------------------
    # Report subcommand
    # ------------------------------------------------------
    # Interactive KEGG map viewer for a finished annotate run. No Snakemake.
    report_parser = subparsers.add_parser(
        "report",
        help="Write an interactive HTML viewer of KEGG pathway maps coloured by a run's accepted and "
             "alternative KOs.",
        epilog=REPORT_EPILOG,
        formatter_class=argparse.RawDescriptionHelpFormatter,
    )
    report_inputs = report_parser.add_argument_group("Inputs & databases")
    report_inputs.add_argument(
        "-a", "--annotation-dir", required=True,
        help="Output directory of `kolach annotate` (reads annotations/kolach_annotations.tsv, "
             "annotations/kolach_evidence.tsv and, when present, metabolism/ tables).")
    report_inputs.add_argument(
        "-D", "--database-dir", default=None,
        help="Directory containing kegg_maps.json (from `kolach download`; `--refresh-kegg` adds it to an "
             f"older directory), ko00001.json and kegg_modules.json (defaults to ${KOLACH_DB_ENV} if set).")
    report_inputs.add_argument(
        "-C", "--compare-dir", default=None,
        help="Optional output directory from `kolach compare` containing kolach_compare_*_enrichment.tsv "
             "to overlay enrichment results onto KEGG maps.")
    report_inputs.add_argument(
        "-M", "--metadata", default=None,
        help="Optional TSV of per-genome metadata columns to display in the report.")

    report_outputs = report_parser.add_argument_group("Genome selection & output")
    report_outputs.add_argument(
        "-g", "--genomes", nargs="+", help="Only include these genomes (default: all genomes of the run).")
    report_outputs.add_argument(
        "-i", "--genome-id",
        help="Name of the run's one genome (default: the name the run recorded, else the directory name; "
             "multi-genome runs use their embedded genome column).")
    report_outputs.add_argument(
        "-o", "--output-file", help="Path of the HTML file (default: <annotation-dir>/visualizations/kolach_pathways.html).")

    # ------------------------------------------------------
    # Plot-genome subcommand
    # ------------------------------------------------------
    # Circular genome plot of a finished run. No Snakemake.
    plot_parser = subparsers.add_parser(
        "plot-genome",
        help="Write a circular genome plot (HTML, with SVG/PNG download) labelling the EMERGE pathway "
             "functions and CAZy substrates encoded on each contig.",
        formatter_class=argparse.RawDescriptionHelpFormatter,
    )
    plot_inputs = plot_parser.add_argument_group("Inputs & databases")
    plot_inputs.add_argument(
        "-a", "--annotation-dir", required=True,
        help="Output directory of `kolach annotate` (reads annotations/kolach_annotations.tsv and, when present, "
             "the metabolism/ specialisation tables).")
    plot_inputs.add_argument(
        "-F", "--gff", nargs="+",
        help="GFF3 file(s) of the genes (default: the run's genes/genes.gff or genes/<genome>.gff, written "
             "when annotate predicted the genes). Genes are matched by their ID attribute, or Prodigal's <contig>_<n>.")
    plot_inputs.add_argument(
        "-c", "--contigs", nargs="+",
        help="Contig FASTA file(s), for exact contig lengths and the GC ring (default: lengths from the GFF).")
    plot_inputs.add_argument(
        "-D", "--database-dir", default=None,
        help=f"kolach database directory; its ko00001.json adds gene symbols to the labels "
             f"(defaults to ${KOLACH_DB_ENV} if set).")
    plot_inputs.add_argument(
        "-M", "--metadata", default=None,
        help="Optional TSV of per-genome metadata columns to display in the genome plot.")

    plot_outputs = plot_parser.add_argument_group("Genome selection & output")
    plot_outputs.add_argument(
        "-g", "--genomes", nargs="+", help="Only plot these genomes (default: every genome with gene positions).")
    plot_outputs.add_argument(
        "-i", "--genome-id",
        help="Name of the run's one genome (default: the name the run recorded, else the directory name; "
             "multi-genome runs use their embedded genome column).")
    plot_outputs.add_argument(
        "-o", "--output-file", help="Path of the HTML file (default: <annotation-dir>/visualizations/kolach_genome_plot.html).")

    # ------------------------------------------------------
    # Compare subcommand
    # ------------------------------------------------------
    # Functional enrichment across groups of genomes (anvi'o's
    # anvi-compute-functional-enrichment-across-genomes). No Snakemake.
    compare_parser = subparsers.add_parser(
        "compare",
        help="Test which KOs, KEGG pathways, KEGG modules, CAZy families, CAZy substrates, or specialisation "
             "pathways are enriched in groups of genomes (anvi'o functional enrichment).",
        epilog=COMPARE_EPILOG,
        formatter_class=argparse.RawDescriptionHelpFormatter,
    )
    compare_inputs = compare_parser.add_argument_group("Inputs")
    compare_inputs.add_argument(
        "-d", "--annotation-dir", default=None,
        help="Output directory of `kolach annotate` (auto-discovers annotations/kolach_annotations.tsv, "
             "metabolism/kolach_metabolic_pathways.tsv, metabolism/kolach_kegg_modules.tsv, and "
             "metabolism/kolach_cazy_substrates.tsv; explicit table flags override).")
    compare_inputs.add_argument(
        "-a", "--annotation-table", default=None,
        help="kolach_annotations.tsv covering all genomes (optional if --annotation-dir is given).")
    compare_inputs.add_argument(
        "-c", "--genome-column", help="Annotation-table column naming each gene's genome (default: 'genome').")
    compare_inputs.add_argument(
        "-k", "--ko-column", default="accepted_ko",
        help="Column with KO identifiers (default: 'accepted_ko').")

    compare_groups_arg = compare_parser.add_argument_group("Groups")
    compare_groups_arg.add_argument(
        "-g", "--groups", default=None,
        help="TSV with a header: 'item' (anvi'o groups-txt) or 'genome', and 'group' "
             "(alternative to --metadata with --group-column).")
    compare_groups_arg.add_argument(
        "-z", "--metadata", default=None,
        help="Per-genome metadata TSV; use with --group-column as an alternative to --groups.")
    compare_groups_arg.add_argument(
        "-l", "--group-column", default=None,
        help="Column in --metadata naming each genome's group (alternative to --groups).")
    compare_groups_arg.add_argument(
        "-u", "--include-ungrouped", action="store_true",
        help="Compare genomes missing from --groups as a group named 'UNGROUPED' (default: exclude them).")

    compare_features = compare_parser.add_argument_group("Features & tables")
    compare_features.add_argument(
        "-f", "--features", nargs="+",
        choices=["ko", "pathway", "cazy", "specialisation", "module", "cazy-substrate"], default=["ko"],
        help="Feature types to test (default: ko). pathway needs --database-dir; cazy needs dbCAN "
             "columns; specialisation needs --metabolic-pathways-table; module needs --modules-table; "
             "cazy-substrate needs --cazy-substrates-table.")
    compare_features.add_argument(
        "-D", "--database-dir", default=None,
        help=f"Directory containing (or to receive) ko00001.json, for --features pathway "
             f"(defaults to ${KOLACH_DB_ENV} if set).")
    compare_features.add_argument(
        "-m", "--metabolic-pathways-table",
        help="kolach_metabolic_pathways.tsv from `annotate --add-specialisations` or `specialise`.")
    compare_features.add_argument(
        "-M", "--modules-table", help="kolach_kegg_modules.tsv from `annotate --add-specialisations` or `specialise`.")
    compare_features.add_argument(
        "-C", "--cazy-substrates-table", default=None,
        help="kolach_cazy_substrates.tsv from `annotate --add-specialisations` or `specialise`.")

    compare_outputs = compare_parser.add_argument_group("Statistics & output")
    compare_outputs.add_argument(
        "-q", "--qlambda", type=qlambda_value,
        help="Maximum lambda for q-value estimation, in [0.05, 1) (default: min(0.95, largest p-value)).")
    compare_outputs.add_argument(
        "-o", "--output-dir", required=True, help="Where to write the enrichment tables.")

    # ------------------------------------------------------
    # Export subcommand
    # ------------------------------------------------------
    export_parser = subparsers.add_parser(
        "export",
        help="Export Kolach consensus annotations to GFF3, GenBank, anvi'o, KEGG Mapper, or FASTA formats.",
        epilog=EXPORT_EPILOG,
        formatter_class=argparse.RawDescriptionHelpFormatter,
    )
    export_inputs = export_parser.add_argument_group("Inputs")
    export_inputs.add_argument(
        "-a", "--annotation-dir", default=None,
        help="Output directory of `kolach annotate` (mutually optional with --annotation-table).")
    export_inputs.add_argument(
        "-t", "--annotation-table", default=None,
        help="Path to kolach_annotations.tsv (overrides --annotation-dir discovery).")
    export_inputs.add_argument(
        "-F", "--gff", nargs="+", default=None,
        help="GFF3 file(s) with gene coordinates (for gff3/genbank export; auto-discovered from --annotation-dir).")
    export_inputs.add_argument(
        "-p", "--protein-fasta", nargs="+", default=None,
        help="Protein FASTA file(s) (for fasta/genbank export; auto-discovered from --annotation-dir).")
    export_inputs.add_argument(
        "-c", "--contigs", nargs="+", default=None,
        help="Contig nucleotide FASTA file(s) (for genbank export).")
    export_inputs.add_argument(
        "-I", "--anvio-gene-map", default=None,
        help="TSV mapping Kolach gene_id to integer gene_callers_id in the target anvi'o contigs database.")

    export_outputs = export_parser.add_argument_group("Outputs & options")
    export_outputs.add_argument(
        "-o", "--output-dir", required=True,
        help="Directory where exported files will be written.")
    export_outputs.add_argument(
        "-f", "--formats", nargs="+", choices=list(EXPORT_FORMATS), default=["kegg-mapper"],
        help="Output formats to write (default: kegg-mapper).")
    export_outputs.add_argument(
        "-A", "--include-alternatives", action="store_true",
        help="Include alternative KOs in addition to accepted_ko where supported.")
    export_outputs.add_argument(
        "-g", "--genomes", nargs="+", default=None,
        help="Only export these genomes (default: all genomes).")

    # ------------------------------------------------------
    # Check subcommand
    # ------------------------------------------------------
    check_parser = subparsers.add_parser(
        "check",
        help="Verify installed tool versions, GPU availability, database completeness, and Slurm profile.",
        epilog=CHECK_EPILOG,
        formatter_class=argparse.RawDescriptionHelpFormatter,
    )
    check_targets = check_parser.add_argument_group("Check targets")
    check_targets.add_argument(
        "-D", "--database-dir", default=None,
        help=f"Optional database directory to check for completeness and valid KEGG caches "
             f"(defaults to ${KOLACH_DB_ENV} if set).")
    check_targets.add_argument(
        "-y", "--slurm-profile", default=None,
        help="Optional Snakemake Slurm profile directory to validate (default: bundled profile).")

    check_output = check_parser.add_argument_group("Output")
    check_output.add_argument(
        "-J", "--json", action="store_true",
        help="Print the check report as machine-readable JSON.")

    return parser


def download_config(args) -> dict:
    """Workflow config for `kolach download`, with native JSON types."""
    database_dir = resolve_database_dir(args.database_dir)
    return {
        "database_dir": database_dir,
        "databases": list(args.databases or []),
        "deepkoala_release": args.deepkoala_release,
        "refresh_kegg": bool(args.refresh_kegg),
        "eggnog_mmseqs": bool(args.eggnog_mmseqs),
    }


def downloaded_databases(database_dir, deepkoala_release="latest", eggnog_mode="diamond") -> list:
    """Annotation databases present in database_dir that the given settings can run.

    Each check mirrors what the annotate step reads, so an auto-selected
    database never fails mid-workflow for want of files.
    """
    root = Path(database_dir).expanduser()
    found = []
    kofam = root / "kofam"
    if (kofam / "profiles.hmm").is_file() and (kofam / "ko_list").is_file():
        found.append("kofam")
    eggnog = root / "eggnog"
    # Same gate as annotate_eggnog's db input.
    if any((eggnog / name).exists() for name in (".download_complete", "eggnog_proteins.dmnd", "eggnog.db")):
        from kolach.methods.eggnog import mmseqs_database

        if eggnog_mode != "mmseqs" or mmseqs_database(eggnog) is not None:
            found.append("eggnog")
    # manifest.json is written last, so an interrupted download (an empty
    # YYYYMM directory) does not count. "latest" picks the newest local
    # release directory, so that one must be complete.
    deepkoala = root / "deepkoala"
    releases = sorted(child.name for child in deepkoala.iterdir()
                      if child.is_dir() and re.fullmatch(r"\d{6}", child.name)) if deepkoala.is_dir() else []
    release = releases[-1] if releases and str(deepkoala_release) == "latest" else str(deepkoala_release)
    if (deepkoala / release / "manifest.json").is_file():
        found.append("deepkoala")
    dbcan = root / "dbcan"
    if dbcan.is_dir():
        from kolach.methods.dbcan import ASSETS

        if all((dbcan / name).is_file() for name in ASSETS):
            found.append("dbcan")
    return found


def annotate_config(args) -> dict:
    """Workflow config for `kolach annotate`, with native JSON types.

    Optional eggNOG settings are omitted when unset so the rules fall back to
    upstream defaults.
    """
    database_dir = resolve_database_dir(args.database_dir)
    config = {
        "database_dir": database_dir,
        "output_dir": args.output_dir,
        "databases": list(args.databases if args.databases is not None
                          else downloaded_databases(database_dir, args.deepkoala_release, args.eggnog_mode)),
        "threads": args.threads,
        "skip_bitscore_heuristic": args.skip_bitscore_heuristic,
        "no_hmmer_prefiltering": args.no_hmmer_prefiltering,
        "heuristic_bitscore_fraction": args.heuristic_bitscore_fraction,
        "heuristic_e_value": args.heuristic_e_value,
        "deepkoala_model": args.deepkoala_model,
        "deepkoala_release": args.deepkoala_release,
        "device": args.device,
        "batch_size": args.batch_size,
        "detail": args.detail,
        "dbcan_keep_raw": args.dbcan_keep_raw,
        "eggnog_mode": args.eggnog_mode,
        "eggnog_min_bitscore": args.eggnog_min_bitscore,
        "eggnog_max_evalue": args.eggnog_max_evalue,
        "eggnog_filter_multi": args.eggnog_filter_multi,
        "conflict_strategy": args.conflict_strategy,
        "add_pathways": args.add_pathways,
        "add_specialisations": args.add_specialisations,
        "add_report": args.add_report,
        "add_genome_plot": args.add_genome_plot,
        "keep_tool_outputs": args.keep_tool_outputs,
        "prodigal_mode": args.prodigal_mode,
        "closed_ends": args.closed_ends,
    }
    genomes, input_type = annotate_input_spec(args)
    if len(genomes) > 1:
        config["genomes"] = genomes
        config["input_type"] = input_type
    elif input_type == "genome":
        config["genome_fasta"] = genomes[0]["fasta"]
    else:
        config["protein_fasta"] = genomes[0]["fasta"]
    if args.add_specialisations:
        # Specialisation needs dbCAN's CAZy evidence; add it rather than fail.
        config["include_signature"] = args.include_signature
        config["write_matrices"] = args.write_matrices
        if "dbcan" not in config["databases"]:
            config["databases"].append("dbcan")
        # Several genomes are grouped by the genome column the combined tables embed.
        if len(genomes) == 1:
            config["genome_id"] = args.genome_id or genomes[0]["name"]
    elif (args.add_report or args.add_genome_plot) and args.genome_id and len(genomes) == 1:
        # The report and genome plot name the one genome too.
        config["genome_id"] = args.genome_id
    elif args.genome_sheet and len(genomes) == 1:
        # Preserve the sheet's genome name for single-row genome sheets.
        config["genome_id"] = args.genome_id or genomes[0]["name"]
    for key in ("eggnog_sensmode", "eggnog_temp_dir", "eggnog_dmnd_block_size", "eggnog_dmnd_index_chunks",
                "prodigal_chunksize", "translation_table", "genome_sheet", "metadata"):
        value = getattr(args, key)
        if value is not None:
            config[key] = value
    if args.executor == "slurm" and args.device == "cuda" and "deepkoala" in config["databases"]:
        resources = {"gpu": 1}
        partition = args.slurm_gpu_partition or args.slurm_partition
        if partition:
            resources["slurm_partition"] = partition
        config["deepkoala_resources"] = resources
    return config


def annotate_input_spec(args) -> tuple[list[dict], str]:
    """The genomes `annotate` runs on and their input type: ``([{name, fasta}], 'genome'|'protein')``.

    One FASTA keeps its gene IDs and is named after its file (or --genome-id / sheet genome).
    Several are combined by the workflow, so their names must be unique and usable inside gene IDs.
    """
    if getattr(args, "genome_sheet", None):
        return load_genome_sheet(args.genome_sheet)
    input_type = "genome" if args.genome_fasta else "protein"
    fastas = expand_inputs(args.protein_fasta or args.genome_fasta)
    if len(fastas) == 1:
        name = genome_name(fastas[0])
        if name == "-":
            # Without --genome-id the file name names the genome, and '-' is the tables' missing-value marker.
            raise ValueError(f"Genome name '-' from '{fastas[0]}' cannot be used; rename the file")
        return [{"name": name, "fasta": str(fastas[0])}], input_type
    return name_genomes(fastas), input_type


def annotate_inputs(args) -> list[dict]:
    """The genomes `annotate` runs on, as [{name, fasta}]."""
    genomes, _ = annotate_input_spec(args)
    return genomes


def main(argv=None):
    parser = build_parser()
    args = parser.parse_args(argv)
    configure_logging(quiet=args.quiet, debug=args.debug)

    if args.command != "specialise" and hasattr(args, "database_dir"):
        args.database_dir = resolve_database_dir(args.database_dir)

    if args.command in ("download", "annotate", "pathway", "report") and not args.database_dir:
        parser.error(f"--database-dir is required (or set the {KOLACH_DB_ENV} environment variable)")

    if args.command == "integrate" and args.add_pathways and not args.database_dir:
        parser.error(
            f"integrate --add-pathways requires --database-dir (or set the {KOLACH_DB_ENV} environment variable)"
        )

    if args.command == "annotate":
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

    slurm_args = None
    if args.command in ("download", "annotate"):
        gpu_partition = getattr(args, "slurm_gpu_partition", None)
        slurm_only = [flag for flag, value in (
            ("--slurm-account", args.slurm_account), ("--slurm-partition", args.slurm_partition),
            ("--slurm-profile", args.slurm_profile), ("--jobs", args.jobs),
            ("--slurm-gpu-partition", gpu_partition)) if value]
        if args.executor == "slurm":
            if not args.slurm_account:
                parser.error("--executor slurm requires --slurm-account")
            if args.slurm_profile and not (Path(args.slurm_profile).expanduser() / "config.yaml").is_file():
                parser.error(f"--slurm-profile must be a directory containing config.yaml: {args.slurm_profile}")
            if gpu_partition and not (args.device == "cuda" and "deepkoala" in args.databases):
                parser.error("--slurm-gpu-partition requires --device cuda and deepkoala among the databases run")
            try:
                slurm_args = slurm_arguments(args)
            except (OSError, ValueError, AttributeError) as exc:
                parser.error(f"invalid Slurm profile: {exc}")
        elif slurm_only:
            parser.error(f"{', '.join(slurm_only)} require(s) --executor slurm")

    if args.command == "download":
        if not args.databases and not args.refresh_kegg:
            parser.error("--databases is required unless --refresh-kegg is given")
        if args.eggnog_mmseqs and "eggnog" not in (args.databases or ()):
            parser.error("--eggnog-mmseqs requires 'eggnog' in --databases")
        config = download_config(args)
        # A dry run resolves the release best-effort, so it still previews offline
        # (the workflow would otherwise query GenomeNet itself).
        if (slurm_args or args.dry_run) and "deepkoala" in config["databases"]:
            from kolach.methods.deepkoala import resolve_release

            try:
                config["deepkoala_release"] = resolve_release(args.deepkoala_release)
            except (OSError, ValueError) as exc:
                if not args.dry_run:
                    parser.exit(1, f"kolach download: error: {exc}\n")
                logger.warning(
                    "could not resolve the DeepKOALA release (%s); previewing it as '%s'",
                    exc, args.deepkoala_release,
                )
            config["deepkoala_release_resolved"] = True
        # A download is done when its files exist: without mtime-only triggers, a
        # kolach upgrade that edits a rule would re-download (and need network).
        extra = ["--rerun-triggers", "mtime"]
        force_rules = []
        if args.refresh_kegg:
            # The KEGG outputs are update() files, so forcing them keeps the old copy
            # until the replacement is validated; --keep-going tries both refreshes.
            force_rules.extend(["download_kegg_hierarchy", "download_kegg_modules", "download_kegg_maps"])
        if args.eggnog_mmseqs:
            from kolach.methods.eggnog import MMSEQS_COMPLETE, mmseqs_database

            eggnog_dir = Path(args.database_dir).expanduser() / "eggnog"
            if (eggnog_dir / MMSEQS_COMPLETE).is_file() and mmseqs_database(eggnog_dir) is None:
                force_rules.append("download_eggnog_mmseqs")
        if force_rules:
            extra += ["--forcerun", *force_rules]
        if args.refresh_kegg:
            extra.append("--keep-going")
        if args.dry_run:
            extra.append("-n")
        returncode = run_workflow("download.smk", config, cores=1, slurm_args=slurm_args,
                                  config_dir=Path(args.database_dir) / ".kolach", extra_args=extra,
                                  quiet=args.quiet, debug=args.debug)
        if returncode != 0:
            sys.exit(returncode)

    elif args.command == "annotate":
        from kolach.analysis.integrate import read_fasta_ids

        if args.prodigal_chunksize is not None:
            logger.warning(
                "--prodigal-chunksize is deprecated and ignored (pyrodigal schedules contigs directly)"
            )
        config = annotate_config(args)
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

    elif args.command == "integrate":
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

    elif args.command == "specialise":
        from kolach.metabolism.specialise import specialise

        directory = Path(args.annotation_dir)
        annotations = read_path(directory, ANNOTATIONS)
        markers = read_path(directory, "kolach_graftm_markers.tsv")
        if Path(args.output_dir).resolve() == directory.resolve():
            parser.error("--output-dir must differ from --annotation-dir")
        try:
            for path in (annotations, markers):
                if not path.is_file():
                    raise FileNotFoundError(f"{path} not found; run `kolach annotate --add-specialisations` first")
            genome_id, genome_column = args.genome_id, None
            metadata = read_path(directory, "kolach_specialisation_metadata.json")
            recorded = json.loads(metadata.read_text(encoding="utf-8")) if metadata.is_file() else {}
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

    elif args.command == "compare":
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

    elif args.command == "report":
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

    elif args.command == "plot-genome":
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

    elif args.command == "export":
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

    elif args.command == "check":
        from kolach.run.check import format_check_report, run_checks

        report = run_checks(database_dir=args.database_dir, slurm_profile=args.slurm_profile)
        print(format_check_report(report, as_json=args.json))
        if report["exit_code"] != 0:
            sys.exit(report["exit_code"])

    elif args.command == "pathway":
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


if __name__ == "__main__":
    main()
