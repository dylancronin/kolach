"""Load and join optional per-genome metadata tables (e.g. CheckM2, GTDB).

A metadata TSV supplies one row per genome with arbitrary extra columns.
The genome identifier column is ``genome`` if present, otherwise the first
column of the table. Missing cells are normalized to ``-`` (configurable),
duplicate or empty genome IDs are rejected, and column collisions with
reserved schema columns are rejected up front.
"""

from __future__ import annotations

from dataclasses import dataclass
import hashlib
from pathlib import Path
from typing import Iterable
import warnings

from kolach.utils.tables import read_table

MISSING_VALUE = "-"


@dataclass(frozen=True)
class GenomeMetadata:
    """Validated per-genome metadata loaded from a user-supplied TSV."""

    columns: tuple[str, ...]
    rows: dict[str, dict[str, str]]
    id_column: str
    path: Path
    sha256: str


def _format_sample(items: list[str], limit: int = 5) -> str:
    shown = ", ".join(items[:limit])
    if len(items) > limit:
        shown += f", ... (+{len(items) - limit} more)"
    return shown


def load_genome_metadata(
    path: str | Path,
    *,
    reserved_columns: Iterable[str] = (),
    missing_value: str = MISSING_VALUE,
) -> GenomeMetadata:
    """Load and validate a per-genome metadata TSV.

    Parameters
    ----------
    path:
        Path to a tab-separated metadata file with a header row.
    reserved_columns:
        Column names that metadata columns must not collide with (e.g.
        ``SPECIALISATION_COLUMNS``).
    missing_value:
        Replacement for empty/whitespace-only metadata cells (default ``"-"``).

    Returns
    -------
    GenomeMetadata
        Immutable container with ``columns``, ``rows`` (``genome -> {col: val}``),
        ``id_column``, resolved ``path``, and ``sha256``.
    """
    resolved = Path(path).expanduser().resolve()
    table = read_table(resolved)
    raw_columns = list(table.columns)

    stripped_columns: list[str] = []
    seen_stripped: set[str] = set()
    dup_columns: list[str] = []
    for col in raw_columns:
        clean = col.strip()
        if not clean:
            raise ValueError(f"Metadata file {resolved} contains an empty or whitespace-only column name")
        if clean in seen_stripped:
            if clean not in dup_columns:
                dup_columns.append(clean)
        else:
            seen_stripped.add(clean)
        stripped_columns.append(clean)
    if dup_columns:
        raise ValueError(
            f"Metadata file {resolved} contains duplicate column name(s) after trimming whitespace: "
            f"{', '.join(dup_columns)}"
        )

    raw_by_clean = dict(zip(stripped_columns, raw_columns))
    id_column = "genome" if "genome" in raw_by_clean else stripped_columns[0]
    meta_columns = [col for col in stripped_columns if col != id_column]

    reserved = {r.strip() for r in reserved_columns}
    collisions = [col for col in meta_columns if col in reserved]
    if collisions:
        raise ValueError(
            f"Metadata column(s) in {resolved} collide with reserved column(s): {', '.join(collisions)}"
        )

    rows: dict[str, dict[str, str]] = {}
    duplicates: list[str] = []
    seen_duplicates: set[str] = set()

    id_values = table[raw_by_clean[id_column]].to_list()
    col_lists = {col: table[raw_by_clean[col]].to_list() for col in meta_columns}

    for idx, raw_gid in enumerate(id_values):
        gid = raw_gid.strip()
        if not gid:
            raise ValueError(f"Empty genome ID at data row {idx + 1} in metadata file {resolved}")
        if gid in rows:
            if gid not in seen_duplicates:
                duplicates.append(gid)
                seen_duplicates.add(gid)
            continue
        record: dict[str, str] = {}
        for col in meta_columns:
            cell = col_lists[col][idx].strip()
            record[col] = cell if cell else missing_value
        rows[gid] = record

    if duplicates:
        raise ValueError(
            f"Duplicate genome ID(s) in metadata file {resolved}: {_format_sample(duplicates)}"
        )

    digest = hashlib.sha256(resolved.read_bytes()).hexdigest()
    return GenomeMetadata(
        columns=tuple(meta_columns),
        rows=rows,
        id_column=id_column,
        path=resolved,
        sha256=digest,
    )


def join_genome_metadata(
    genomes: Iterable[str],
    metadata: GenomeMetadata,
    *,
    missing_value: str = MISSING_VALUE,
    warn_unmatched: bool = True,
) -> dict[str, dict[str, str]]:
    """Map each genome in ``genomes`` to its metadata values, filling missing genomes.

    Emits warnings when genomes in the run are missing from ``metadata`` or when
    ``metadata`` contains extra genomes absent from the run (unless
    ``warn_unmatched=False``).
    """
    genome_list = list(dict.fromkeys(genomes))
    genome_set = set(genome_list)
    meta_set = set(metadata.rows)

    if warn_unmatched:
        missing = [g for g in genome_list if g not in meta_set]
        if missing:
            warnings.warn(
                f"Genome(s) missing from metadata '{metadata.path.name}' "
                f"(filled with '{missing_value}'): {_format_sample(missing)}",
                UserWarning,
                stacklevel=2,
            )
        extra = [g for g in metadata.rows if g not in genome_set]
        if extra:
            warnings.warn(
                f"Metadata '{metadata.path.name}' contains genome(s) not present in this run: "
                f"{_format_sample(extra)}",
                UserWarning,
                stacklevel=2,
            )

    empty_record = {col: missing_value for col in metadata.columns}
    return {
        genome: dict(metadata.rows[genome]) if genome in metadata.rows else dict(empty_record)
        for genome in genome_list
    }


def metadata_for_report(
    genomes: Iterable[str],
    metadata_path: str | Path,
    *,
    missing_value: str = MISSING_VALUE,
    warn_unmatched: bool = True,
) -> dict:
    """Load and join metadata into a JSON-serializable structure for HTML reports.

    Returns ``{"columns": [...], "genomes": {genome_id: {col: val, ...}}}``.
    """
    meta = load_genome_metadata(metadata_path, missing_value=missing_value)
    joined = join_genome_metadata(
        genomes, meta, missing_value=missing_value, warn_unmatched=warn_unmatched
    )
    return {
        "columns": list(meta.columns),
        "genomes": joined,
    }
