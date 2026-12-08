"""End-of-run QC summary for `kolach annotate`."""

from pathlib import Path

from kolach.run.layout import ANNOTATIONS, read_path
from kolach.utils.tables import read_table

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
