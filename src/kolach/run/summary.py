"""End-of-run QC summary for `kolach annotate`."""

from collections import Counter
from pathlib import Path
from typing import Iterable

from kolach.run.layout import ANNOTATIONS, GENOME_SUMMARY, output_path as layout_output_path, read_path
from kolach.run.metadata import join_genome_metadata, load_genome_metadata
from kolach.utils.tables import read_table, write_records

CONSENSUS_LEVEL_ORDER = (
    "unanimous",
    "majority",
    "single_tool",
    "single_tool_with_candidate",
    "dual_candidate",
    "conflict",
    "conflict_priority",
    "unannotated",
)

MODULES_TABLE = "kolach_kegg_modules.tsv"
PATHWAYS_TABLE = "kolach_metabolic_pathways.tsv"
CAZY_TABLE = "kolach_cazy_substrates.tsv"

GENOME_SUMMARY_COLUMNS = frozenset({
    "genome",
    "total_genes",
    "annotated_genes",
    "annotated_pct",
    *CONSENSUS_LEVEL_ORDER,
    "dbcan_genes",
    "called_kegg_modules",
    "called_emerge_pathways",
    "called_cazy_substrates",
})


def _count_called(path: Path) -> int | None:
    """Count rows with truthy `called` in a metabolism table, or None if absent."""
    if not path.is_file():
        return None
    table = read_table(path)
    if "called" not in table.columns:
        return None
    if table.is_empty():
        return 0
    return int(table["called"].str.strip_chars().str.to_lowercase().is_in(["true", "1", "yes"]).sum())


def compute_qc_summary(output_dir, *, include_specialisations: bool = True) -> dict | None:
    """Compute a compact QC summary from a finished `kolach annotate` output directory.

    Returns None when `annotations/kolach_annotations.tsv` is absent. During
    annotation, the workflow settings determine whether to read metabolism tables.
    """
    output_dir = Path(output_dir).expanduser()
    annotations_path = read_path(output_dir, ANNOTATIONS)
    if not annotations_path.is_file():
        return None
    table = read_table(annotations_path)
    total_genes = int(table.height)

    if "accepted_ko" in table.columns and total_genes:
        kos = table["accepted_ko"].str.strip_chars()
        annotated_genes = int(((kos != "") & (kos != "-")).sum())
    else:
        annotated_genes = 0
    annotated_pct = round(100.0 * annotated_genes / total_genes, 2) if total_genes else 0.0

    consensus_levels: dict[str, int] = {}
    if "consensus_level" in table.columns and total_genes:
        raw_counts = {
            str(level): int(count)
            for level, count in table.group_by("consensus_level", maintain_order=True).len().iter_rows()
        }
        for level in CONSENSUS_LEVEL_ORDER:
            if level in raw_counts:
                consensus_levels[level] = raw_counts.pop(level)
        for level in sorted(raw_counts):
            consensus_levels[level] = raw_counts[level]

    if "genome" in table.columns:
        genomes = int(table["genome"].n_unique())
    else:
        genomes = 1 if total_genes else 0

    return {
        "total_genes": total_genes,
        "annotated_genes": annotated_genes,
        "annotated_pct": annotated_pct,
        "genomes": genomes,
        "consensus_levels": consensus_levels,
        **{
            key: _count_called(read_path(output_dir, table_name)) if include_specialisations else None
            for key, table_name in (
                ("called_kegg_modules", MODULES_TABLE),
                ("called_emerge_pathways", PATHWAYS_TABLE),
                ("called_cazy_substrates", CAZY_TABLE),
            )
        },
    }


def format_qc_summary(summary: dict) -> str:
    """Format a QC summary dictionary for compact stderr display."""
    genome_suffix = f", {summary['genomes']} genomes" if summary.get("genomes", 0) > 1 else ""
    lines = [
        f"[kolach] QC summary: {summary['total_genes']} genes, "
        f"{summary['annotated_genes']} annotated ({summary['annotated_pct']:.1f}%){genome_suffix}"
    ]
    levels = summary.get("consensus_levels") or {}
    if levels:
        parts = [f"{level}={count}" for level, count in levels.items()]
        lines.append("  Consensus: " + ", ".join(parts))
    called_parts = []
    for key, label in (
        ("called_kegg_modules", "KEGG modules"),
        ("called_emerge_pathways", "EMERGE pathways"),
        ("called_cazy_substrates", "CAZy substrates"),
    ):
        value = summary.get(key)
        if value is not None:
            called_parts.append(f"{label}={value}")
    if called_parts:
        lines.append("  Called: " + ", ".join(called_parts))
    return "\n".join(lines)


def _count_called_by_genome(path: Path, *, default_genome: str | None = None) -> dict[str, int] | None:
    """Per-genome count of rows with truthy `called` in a metabolism table, or None if absent."""
    if not path.is_file():
        return None
    table = read_table(path)
    if "called" not in table.columns:
        return None
    if table.is_empty():
        return {}
    called = table["called"].str.strip_chars().str.to_lowercase().is_in(["true", "1", "yes"])
    if "genome" in table.columns:
        counts: Counter[str] = Counter()
        for genome, is_called in zip(table["genome"].to_list(), called.to_list()):
            if is_called:
                counts[genome.strip()] += 1
        return dict(counts)
    total = int(called.sum())
    return {default_genome: total} if default_genome is not None else {}


def compute_genome_summary(
    output_dir,
    *,
    include_specialisations: bool = True,
    genome_id: str | None = None,
    genome_order: Iterable[str] | None = None,
    metadata_path: str | Path | None = None,
) -> tuple[list[str], list[dict]]:
    """Compute per-genome QC summary rows from a finished `kolach annotate` output directory.

    Returns ``(columns, rows)`` ready for ``write_records``.
    """
    out_dir = Path(output_dir).expanduser()
    annotations_path = read_path(out_dir, ANNOTATIONS)
    if not annotations_path.is_file():
        raise FileNotFoundError(f"Annotation table not found: {annotations_path}")

    table = read_table(annotations_path)
    total_rows = int(table.height)

    has_genome_col = "genome" in table.columns
    has_accepted_ko = "accepted_ko" in table.columns
    has_consensus = "consensus_level" in table.columns
    has_dbcan = "dbcan_id" in table.columns

    fallback_genome = (genome_id.strip() if isinstance(genome_id, str) and genome_id.strip() else None)
    if fallback_genome is None:
        fallback_genome = out_dir.resolve().name or "genome"

    if has_genome_col:
        row_genomes = [value.strip() for value in table["genome"].to_list()]
    else:
        row_genomes = [fallback_genome] * total_rows

    ordered_genomes: list[str] = []
    seen_genomes: set[str] = set()
    if genome_order is not None:
        for name in genome_order:
            clean = str(name).strip()
            if clean and clean not in seen_genomes:
                ordered_genomes.append(clean)
                seen_genomes.add(clean)
    for name in row_genomes:
        if name not in seen_genomes:
            ordered_genomes.append(name)
            seen_genomes.add(name)
    if not ordered_genomes:
        ordered_genomes = [fallback_genome]

    gene_counts: Counter[str] = Counter()
    annotated_counts: Counter[str] = Counter()
    dbcan_counts: Counter[str] = Counter()
    consensus_counts: dict[str, Counter[str]] = {name: Counter() for name in ordered_genomes}
    extra_levels: set[str] = set()

    kos = [value.strip() for value in table["accepted_ko"].to_list()] if has_accepted_ko else [""] * total_rows
    levels = [value.strip() for value in table["consensus_level"].to_list()] if has_consensus else [""] * total_rows
    dbcans = [value.strip() for value in table["dbcan_id"].to_list()] if has_dbcan else [""] * total_rows

    for genome, ko, level, dbcan in zip(row_genomes, kos, levels, dbcans):
        gene_counts[genome] += 1
        if has_accepted_ko and ko and ko != "-":
            annotated_counts[genome] += 1
        if has_consensus and level:
            consensus_counts.setdefault(genome, Counter())[level] += 1
            if level not in CONSENSUS_LEVEL_ORDER:
                extra_levels.add(level)
        if has_dbcan and dbcan and dbcan != "-":
            dbcan_counts[genome] += 1

    consensus_columns = [*CONSENSUS_LEVEL_ORDER, *sorted(extra_levels)]
    columns = ["genome", "total_genes", "annotated_genes", "annotated_pct", *consensus_columns]
    if has_dbcan:
        columns.append("dbcan_genes")

    specialisation_counts: dict[str, dict[str, int]] = {}
    if include_specialisations:
        default_spec_genome = ordered_genomes[0] if len(ordered_genomes) == 1 else None
        for col_name, table_name in (
            ("called_kegg_modules", MODULES_TABLE),
            ("called_emerge_pathways", PATHWAYS_TABLE),
            ("called_cazy_substrates", CAZY_TABLE),
        ):
            counts = _count_called_by_genome(read_path(out_dir, table_name), default_genome=default_spec_genome)
            if counts is not None:
                columns.append(col_name)
                specialisation_counts[col_name] = counts

    joined_metadata: dict[str, dict[str, str]] | None = None
    metadata_columns: tuple[str, ...] = ()
    if metadata_path not in (None, "", "None"):
        meta = load_genome_metadata(metadata_path, reserved_columns=columns)
        joined_metadata = join_genome_metadata(ordered_genomes, meta)
        metadata_columns = meta.columns
        columns.extend(metadata_columns)

    rows: list[dict] = []
    for genome in ordered_genomes:
        total = gene_counts.get(genome, 0)
        annotated = annotated_counts.get(genome, 0)
        pct = round(100.0 * annotated / total, 2) if total else 0.0
        row: dict[str, object] = {
            "genome": genome,
            "total_genes": total,
            "annotated_genes": annotated,
            "annotated_pct": f"{pct:.2f}",
        }
        level_counter = consensus_counts.get(genome, Counter())
        for level in consensus_columns:
            row[level] = level_counter.get(level, 0)
        if has_dbcan:
            row["dbcan_genes"] = dbcan_counts.get(genome, 0)
        for col_name, counts in specialisation_counts.items():
            row[col_name] = counts.get(genome, 0)
        if joined_metadata is not None:
            row.update(joined_metadata[genome])
        rows.append(row)

    return columns, rows


def write_genome_summary(
    output_dir,
    destination: str | Path | None = None,
    *,
    include_specialisations: bool = True,
    genome_id: str | None = None,
    genome_order: Iterable[str] | None = None,
    metadata_path: str | Path | None = None,
) -> Path:
    """Compute and write `annotations/kolach_genome_summary.tsv`."""
    out_dir = Path(output_dir).expanduser()
    target = Path(destination) if destination is not None else layout_output_path(out_dir, GENOME_SUMMARY)
    columns, rows = compute_genome_summary(
        out_dir,
        include_specialisations=include_specialisations,
        genome_id=genome_id,
        genome_order=genome_order,
        metadata_path=metadata_path,
    )
    target.parent.mkdir(parents=True, exist_ok=True)
    write_records(rows, target, columns)
    return target
