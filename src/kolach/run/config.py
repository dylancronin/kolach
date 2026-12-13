"""Typed CLI options serialized to native JSON values for Snakemake."""
from dataclasses import asdict, dataclass, fields
import os

from kolach.databases.discovery import downloaded_databases
from kolach.run.genomes import expand_inputs, genome_name, load_genome_sheet, name_genomes
from kolach.utils.logging import get_logger

logger = get_logger(__name__)
KOLACH_DB_ENV = "KOLACH_DB"


def resolve_database_dir(database_dir: str | None) -> str | None:
    """Return an explicit --database-dir or fall back to the KOLACH_DB environment variable."""
    if database_dir:
        return database_dir
    env_value = os.environ.get(KOLACH_DB_ENV, "").strip()
    if env_value:
        logger.debug("Using database directory from %s: %s", KOLACH_DB_ENV, env_value)
    return env_value or None


@dataclass(frozen=True)
class DownloadConfig:
    database_dir: str
    databases: list[str]
    deepkoala_release: str
    refresh_kegg: bool
    eggnog_mmseqs: bool


def download_config(args) -> dict:
    return asdict(DownloadConfig(resolve_database_dir(args.database_dir), list(args.databases or []),
                                 args.deepkoala_release, args.refresh_kegg, args.eggnog_mmseqs))


@dataclass(frozen=True)
class AnnotationConfig:
    """Workflow settings in manifest order. Omit unset and inapplicable fields."""

    database_dir: str
    output_dir: str
    databases: list[str]
    threads: int
    skip_bitscore_heuristic: bool
    no_hmmer_prefiltering: bool
    heuristic_bitscore_fraction: float
    heuristic_e_value: float
    deepkoala_model: str
    deepkoala_release: str
    device: str
    batch_size: int
    detail: bool
    dbcan_keep_raw: bool
    eggnog_mode: str
    eggnog_min_bitscore: float
    eggnog_max_evalue: float
    eggnog_filter_multi: str
    conflict_strategy: str
    add_pathways: bool
    add_specialisations: bool
    add_report: bool
    add_genome_plot: bool
    keep_tool_outputs: bool
    prodigal_mode: str
    closed_ends: bool
    genomes: list[dict[str, str]] | None
    input_type: str | None
    genome_fasta: str | None
    protein_fasta: str | None
    include_signature: bool | None
    write_matrices: bool | None
    genome_id: str | None
    eggnog_sensmode: str | None
    eggnog_temp_dir: str | None
    eggnog_dmnd_block_size: float | None
    eggnog_dmnd_index_chunks: int | None
    prodigal_chunksize: int | None
    translation_table: str | int | None
    genome_sheet: str | None
    metadata: str | None
    deepkoala_resources: dict[str, str | int] | None

    def to_config(self) -> dict:
        return {key: value for key, value in asdict(self).items() if value is not None}


def annotate_config(args, *, inputs: tuple[list[dict], str] | None = None) -> dict:
    """Workflow config for `kolach annotate`, with native JSON types.

    Optional eggNOG settings are omitted when unset so the rules fall back to
    upstream defaults.
    """
    database_dir = resolve_database_dir(args.database_dir)
    databases = (list(args.databases) if args.databases is not None
                 else downloaded_databases(database_dir, args.deepkoala_release, args.eggnog_mode))
    if args.add_specialisations and "dbcan" not in databases:
        databases.append("dbcan")

    genomes, input_type = inputs if inputs is not None else annotate_input_spec(args)
    single = len(genomes) == 1
    genome_id = None
    if single:
        if args.add_specialisations or args.genome_sheet:
            genome_id = args.genome_id or genomes[0]["name"]
        elif args.add_report or args.add_genome_plot:
            genome_id = args.genome_id or None

    resources = None
    if args.executor == "slurm" and args.device == "cuda" and "deepkoala" in databases:
        resources = {"gpu": 1}
        partition = args.slurm_gpu_partition or args.slurm_partition
        if partition:
            resources["slurm_partition"] = partition

    # The remaining fields are one-to-one CLI options, with defaults owned by argparse.
    resolved = dict(
        database_dir=database_dir, databases=databases,
        genomes=None if single else genomes, input_type=None if single else input_type,
        genome_fasta=genomes[0]["fasta"] if single and input_type == "genome" else None,
        protein_fasta=genomes[0]["fasta"] if single and input_type == "protein" else None,
        include_signature=args.include_signature if args.add_specialisations else None,
        write_matrices=args.write_matrices if args.add_specialisations else None,
        genome_id=genome_id, deepkoala_resources=resources,
    )
    direct = {field.name: getattr(args, field.name) for field in fields(AnnotationConfig)
              if field.name not in resolved}
    return AnnotationConfig(**resolved, **direct).to_config()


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
