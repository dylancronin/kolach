"""Integrate KOfam, DeepKOALA and eggNOG evidence into one KO call per gene.

The input adapters retain the best hit for each tool, gene and KO, parsing
tool tables and numeric metrics directly into Polars. `decide_gene`
disambiguates eggNOG seed groups and resolves consensus in Python. Polars
joins those decisions to the tool metrics and evidence. Integration returns
both tables with the same text and missing-value marker as the TSVs.
"""

import bz2
from collections import Counter
from contextlib import ExitStack, contextmanager
import csv
from dataclasses import dataclass, field
import gzip
import io
from itertools import groupby, islice
import lzma
import math
from operator import itemgetter
from pathlib import Path
import re
import tarfile
from threading import Lock
from typing import NamedTuple, Optional, Union
import warnings
import zipfile

import polars as pl

from kolach.methods.dbcan import (
    COMBINED_EVIDENCE_NAMES, SUMMARY_COLUMNS as DBCAN_SUMMARY_COLUMNS, read_evidence_table, read_summary_table,
)
from kolach.utils.tables import PYTHON_WHITESPACE, lookup, open_text, write_text_table

KO_PATTERN = r"K\d{5}"
KO_REGEX = re.compile(rf"\b{KO_PATTERN}\b")
_KO_DELIMITERS = re.compile(r"[,+;\s|]+")

# Per-hit status against the tool's own cutoffs. heuristic_rescued is KOfam's
# own tier and is never merged with below_threshold.
THRESHOLD_PASSING = "threshold_passing"
HEURISTIC_RESCUED = "heuristic_rescued"
BELOW_THRESHOLD = "below_threshold"
UNKNOWN = "unknown"
# When a tool reports a gene/KO pair more than once, the best status wins.
STATUS_RANK = {THRESHOLD_PASSING: 3, HEURISTIC_RESCUED: 2, BELOW_THRESHOLD: 1, UNKNOWN: 0}
TOOLS = ("kofam", "deepkoala", "eggnog")
# With conflict_strategy="priority", the first of these tools with a confident call wins a conflict.
CONFLICT_PRIORITY = ("kofam", "eggnog", "deepkoala")
# KOfam's explicit `assignment` column (lowercased); other values fall back to the threshold.
KOFAM_ASSIGNMENTS = {"threshold": THRESHOLD_PASSING, "*": THRESHOLD_PASSING, "rescued": HEURISTIC_RESCUED,
                     "below_threshold": BELOW_THRESHOLD, "below": BELOW_THRESHOLD, "none": BELOW_THRESHOLD}

EVIDENCE_COLUMNS = [
    "gene_id", "ko", "method", "bit_score", "e_value",
    "domain_bit_score", "domain_e_value", "score_type",
    "bit_score_threshold", "e_value_threshold",
    "deepkoala_probability", "deepkoala_threshold", "eggnog_shared_seed_hit",
    "original_status", "cross_method_status", "consensus_level", "supporting_methods",
]
DBCAN_EVIDENCE_COLUMNS = ["dbcan_feature_type", *COMBINED_EVIDENCE_NAMES.values(), "dbcan_method"]
DBCAN_FEATURE_TYPES = {"hmm": "cazy_family", "dbCANsub": "cazy_subfamily", "diamond": "cazy_alignment"}
EGGNOG_EXTRA_COLUMNS = [
    "eggnog_pfams", "eggnog_cog_category", "eggnog_ec", "eggnog_preferred_name",
]
SUMMARY_COLUMNS = [
    "gene_id", "accepted_ko", "alternative_kos", "definition", "alternative_definition",
    "consensus_level", "evidence", "kofam_ko", "kofam_score_type",
    "kofam_bit_score", "kofam_evalue", "kofam_assignment", "kofam_threshold",
    "deepkoala_ko", "deepkoala_candidate_ko", "deepkoala_score", "deepkoala_threshold",
    "eggnog_ko", "eggnog_candidate_ko", "eggnog_bit_score", "eggnog_evalue",
    *EGGNOG_EXTRA_COLUMNS,
]
# One row per gene/KO hit of any tool; columns a tool does not report stay null.
SOURCE = pl.Struct({"group": pl.String, "is_multi": pl.Boolean, "status": pl.String})
HIT_SCHEMA = {
    "gene_id": pl.String, "ko": pl.String, "method": pl.String, "original_status": pl.String,
    "bit_score": pl.Float64, "e_value": pl.Float64, "domain_bit_score": pl.Float64, "domain_e_value": pl.Float64,
    "score_type": pl.String, "bit_score_threshold": pl.Float64, "e_value_threshold": pl.Float64,
    "deepkoala_probability": pl.Float64, "deepkoala_threshold": pl.Float64, "eggnog_shared_seed_hit": pl.Boolean,
    # KOfam's own fields, for the gene summary and definitions.
    "threshold": pl.Float64, "assignment": pl.String, "definition": pl.String,
    "selected_bit_score": pl.Float64, "selected_e_value": pl.Float64, "selected_score_type": pl.String,
    # eggNOG: every input row (seed group) that named this gene/KO; see `eggnog_hits`.
    "eggnog_sources": pl.List(SOURCE),
}


class Integration(NamedTuple):
    """TSV text, with one summary row per gene and one evidence row per tool or dbCAN domain hit."""

    summary: pl.DataFrame
    evidence: pl.DataFrame


# KO cells, FASTA IDs and KO definitions

def parse_kos(val: Optional[str]) -> set[str]:
    """KO tokens in a cell, split on the delimiters tools use; a missing cell has none."""
    if val is None:
        return set()
    # Search per token so a token such as "K00001/K00002" still yields one KO.
    matches = (KO_REGEX.search(token) for token in _KO_DELIMITERS.split(str(val).strip()))
    return {match.group(0) for match in matches if match}


def format_kos(kos) -> str:
    """KOs as a sorted comma-separated cell; '-' when there are none."""
    return ",".join(sorted(kos)) if kos else "-"


def read_fasta_ids(fasta_path: Union[str, Path]) -> list[str]:
    """The first token of each header, in order; a repeated ID is an error."""
    gene_ids = []
    with open_text(Path(fasta_path).expanduser().resolve()) as handle:
        for line in handle:
            if line.startswith(">") and line[1:].split():
                gene_ids.append(line[1:].split()[0])
    duplicates = [gid for gid, count in Counter(gene_ids).items() if count > 1]
    if duplicates:
        shown = ", ".join(duplicates[:5]) + (", ..." if len(duplicates) > 5 else "")
        raise ValueError(
            f"Protein FASTA '{fasta_path}' contains {len(duplicates)} duplicate gene ID(s): {shown}. "
            "Gene IDs (first header token) must be unique."
        )
    return gene_ids


def load_ko_definitions(ko_list_path: Optional[Union[str, Path]]) -> dict[str, str]:
    """KO -> definition from a KOfam ko_list (last column); missing or unreadable files give none."""
    definitions = {}
    if not ko_list_path or not Path(ko_list_path).expanduser().is_file():
        return definitions
    path = Path(ko_list_path).expanduser().resolve()
    try:
        with open_text(path) as handle:
            for line in handle:
                parts = line.rstrip("\r\n").split("\t")
                if len(parts) >= 2 and KO_REGEX.fullmatch(parts[0].strip()):
                    definitions[parts[0].strip()] = parts[-1].strip()
    except (OSError, UnicodeError) as exc:
        warnings.warn(f"Could not read KO definitions from '{path}': {exc}. "
                      "Falling back to per-tool definitions.", RuntimeWarning, stacklevel=2)
    return definitions


def get_single_ko_definition(ko: str, ko_definitions: dict, evidence_definitions: Optional[dict] = None) -> str:
    """The ko_list definition, else the one a KOfam hit carried, else '-'."""
    for definitions in (ko_definitions, evidence_definitions or {}):
        definition = definitions.get(ko)
        if definition and definition != "-":
            return str(definition).strip()
    return "-"


def resolve_definition_for_kos(kos, ko_definitions: dict, evidence_definitions: Optional[dict] = None) -> str:
    """One KO's definition, or 'KO: definition' pairs for several (those without one are left out)."""
    if len(kos) == 1:
        return get_single_ko_definition(next(iter(kos)), ko_definitions, evidence_definitions)
    parts = [f"{ko}: {definition}" for ko in sorted(kos)
             if (definition := get_single_ko_definition(ko, ko_definitions, evidence_definitions)) != "-"]
    return "; ".join(parts) or "-"


# 1. Read: tool tables -> hits

_NA_VALUES = frozenset({
    "", "#N/A", "#N/A N/A", "#NA", "-1.#IND", "-1.#QNAN", "-NaN", "-nan",
    "1.#IND", "1.#QNAN", "<NA>", "N/A", "NA", "NULL", "NaN", "None", "n/a", "nan", "null",
})
_CSV_FIELD_LIMIT_LOCK = Lock()


@contextmanager
def _open_tool_source(source):
    """Open a tool table or the single member of an archive as UTF-8 text."""
    path = Path(source)
    suffix = path.suffix.lower()
    with ExitStack() as stack:
        if suffix == ".zip":
            archive = stack.enter_context(zipfile.ZipFile(path))
            members = [info for info in archive.infolist() if not info.is_dir()]
            open_member = archive.open
        elif path.name.lower().endswith((".tar", ".tar.gz", ".tar.bz2", ".tar.xz")):
            archive = stack.enter_context(tarfile.open(path))
            members = [member for member in archive if member.isfile()]
            open_member = archive.extractfile
        else:
            opener = {".gz": gzip.open, ".gzip": gzip.open, ".bz2": bz2.open,
                      ".xz": lzma.open, ".lzma": lzma.open}.get(suffix, open)
            yield stack.enter_context(opener(path, "rt", encoding="utf-8-sig", newline=""))
            return

        if len(members) != 1:
            raise ValueError(f"Expected one table in archive '{path}', found {len(members)} files")
        stream = open_member(members[0])
        yield stack.enter_context(io.TextIOWrapper(stream, encoding="utf-8-sig", newline=""))


def _dedupe_columns(names: list[str]) -> list[str]:
    """Rename repeated column names as name.1, name.2, ..., matching historical table parsing."""
    seen: set[str] = set()
    counts: dict[str, int] = {}
    result: list[str] = []
    for name in names:
        candidate = name
        while candidate in seen:
            counts[name] = counts.get(name, 0) + 1
            candidate = f"{name}.{counts[name]}"
        seen.add(candidate)
        result.append(candidate)
    return result


def _iter_tsv_lines(handle, skiprows: Optional[set[int]] = None):
    """Yield physical lines from `handle`, skipping `skiprows` and unquoted blank/space-only lines.

    Raises ValueError if the stream ends inside an unterminated quoted field.
    """
    state = 0  # 0=START_FIELD, 1=IN_UNQUOTED, 2=IN_QUOTED, 3=AFTER_QUOTE
    for index, line in enumerate(handle):
        if skiprows is not None and index in skiprows:
            continue
        if state != 2 and not line.strip(" \r\n"):
            continue
        if state == 2 or '"' in line:
            for ch in line:
                if state == 0:
                    if ch == '"':
                        state = 2
                    elif ch not in "\t\r\n":
                        state = 1
                elif state == 1:
                    if ch in "\t\r\n":
                        state = 0
                elif state == 2:
                    if ch == '"':
                        state = 3
                else:
                    if ch == '"':
                        state = 2
                    elif ch in "\t\r\n":
                        state = 0
                    else:
                        state = 1
        yield line
    if state == 2:
        raise ValueError("EOF inside string")


def _read_tool_table(source, *, header: Optional[int] = 0, names: Optional[list[str]] = None,
                     skiprows: Optional[list[int]] = None) -> pl.DataFrame:
    """Read a tool's tab-separated table as a polars table of strings (null for missing cells).

    Preserves the historical handling of irregular tool tables: missing-value
    tokens (NA, null, ...), compression inferred from the filename, blank and
    space-only lines skipped, short rows padded, a wider first data row treated
    as leading index columns, repeated header names suffixed (x.1), and
    unterminated quotes or wider later rows rejected.
    """
    if names is not None and len(set(names)) != len(names):
        raise ValueError("Duplicate names are not allowed.")
    skip = set(skiprows) if skiprows is not None else None

    def _parse(handle) -> pl.DataFrame:
        reader = csv.reader(_iter_tsv_lines(handle, skip), delimiter="\t")
        if names is not None:
            columns = list(names)
        else:
            raw_header = next(reader, None)
            if raw_header is None:
                raise ValueError("No columns to parse from file")
            columns = _dedupe_columns(raw_header)
        n_cols = len(columns)
        col_data: list[list[Optional[str]]] = [[] for _ in range(n_cols)]
        index_cols: Optional[int] = None
        expected_width = n_cols
        na = _NA_VALUES
        for row in reader:
            if not row:
                continue
            width = len(row)
            if index_cols is None:
                index_cols = max(0, width - n_cols)
                expected_width = n_cols + index_cols
            elif width > expected_width:
                raise ValueError(f"Expected {expected_width} fields, saw {width}")
            for i in range(n_cols):
                pos = index_cols + i
                cell = row[pos] if pos < width else ""
                col_data[i].append(None if cell in na else cell)
        return pl.DataFrame({name: pl.Series(values, dtype=pl.String)
                             for name, values in zip(columns, col_data)})

    def parse(handle):
        start = handle.tell()
        try:
            return _parse(handle)
        except csv.Error as exc:
            if not str(exc).startswith("field larger than field limit"):
                raise
            # csv's field limit is process-wide. Raise it only for the retry,
            # then restore the caller's limit before another retry can begin.
            with _CSV_FIELD_LIMIT_LOCK:
                previous = csv.field_size_limit(2**31 - 1)
                try:
                    handle.seek(start)
                    return _parse(handle)
                finally:
                    csv.field_size_limit(previous)

    if isinstance(source, (str, Path)):
        with _open_tool_source(source) as handle:
            return parse(handle)
    return parse(source)


def _named(table: pl.DataFrame, aliases: dict, *, legacy: dict, normalise=str.lower) -> pl.DataFrame:
    """Select the first recognised alias, falling back to an exact legacy column name."""
    names = {normalise(name): name for name in reversed(table.columns)}  # the first column of a normalised name
    chosen = {}
    for target, candidates in aliases.items():
        found = next((names[candidate] for candidate in candidates if candidate in names), None)
        if found is None:
            found = legacy.get(target)
        if found in table.columns:
            chosen[target] = found
    return table.select(pl.col(column).alias(target) for target, column in chosen.items())


def _parse_numbers(table: pl.DataFrame, scores: list[str], evalues: tuple[str, ...] = ()) -> pl.DataFrame:
    """Parse score and E-value columns to numbers with exact IEEE-754 rounding.

    All-integer score columns stay integer (Int64/UInt64) so values outside
    Float64's exact integer range keep every digit. A literal that overflows
    (e.g. 1e400) is missing; 'inf' itself stays infinite.
    """
    def parse_float(column: str) -> pl.Expr:
        text = pl.col(column).str.strip_chars(" \t\n\r\x0b\x0c")
        value = text.cast(pl.Float64, strict=False)
        overflowed = value.is_infinite() & ~text.str.to_lowercase().str.contains("inf")
        return pl.when(value.is_nan() | overflowed).then(None).otherwise(value).alias(column)

    def score(column: str):
        if column not in table.columns:
            return pl.lit(None, pl.Float64).alias(column)
        series = table[column]
        if series.len() > 0 and series.null_count() == 0:
            stripped = series.str.strip_chars(" \t\n\r\x0b\x0c")
            for int_dtype in (pl.Int64, pl.UInt64):
                parsed = stripped.cast(int_dtype, strict=False)
                if parsed.null_count() == 0:
                    return parsed.alias(column)
        return parse_float(column)

    def evalue(column: str):
        if column not in table.columns:
            return pl.lit(None, pl.Float64).alias(column)
        return parse_float(column)

    return table.with_columns(*(score(name) for name in scores), *(evalue(name) for name in evalues))


def _strip(column: str) -> pl.Expr:
    """The column's text stripped as Python's str.strip does."""
    return pl.col(column).str.strip_chars(PYTHON_WHITESPACE)


def _text(column: str) -> pl.Expr:
    """Stripped text; missing or blank cells become '-'."""
    stripped = _strip(column)
    return pl.when(stripped == "").then(None).otherwise(stripped).fill_null("-").alias(column)


def _lowered(column: str) -> pl.Expr:
    """Stripped, lowercased text; '' when missing."""
    return _strip(column).fill_null("").str.to_lowercase()


def _threshold_status(score: pl.Expr, cutoff: pl.Expr) -> pl.Expr:
    """Passing when score >= cutoff, below otherwise; unknown unless both are finite."""
    score, cutoff = score.cast(pl.Float64), cutoff.cast(pl.Float64)
    return (pl.when(score.is_finite() & cutoff.is_finite())
            .then(pl.when(score >= cutoff).then(pl.lit(THRESHOLD_PASSING)).otherwise(pl.lit(BELOW_THRESHOLD)))
            .otherwise(pl.lit(UNKNOWN)))


def _check_gene_ids(table: pl.DataFrame, path: Path, method: str) -> pl.DataFrame:
    """Reject missing or blank gene IDs, then strip them.

    Rows are reported as 2 + the record's position, the historical numbering
    (the file line when there are no blank or comment lines).
    """
    blank = table.select(_strip("gene_id").fill_null("") == "").to_series()
    if blank.any():
        rows = ", ".join(str(index + 2) for index in blank.arg_true()[:5].to_list())
        raise ValueError(f"{method} file '{path}' contains missing or blank gene IDs at row(s): {rows}")
    return table.with_columns(_strip("gene_id"))


def _best_hits(hits: pl.DataFrame, metrics: list[tuple[str, bool]]) -> pl.DataFrame:
    """One row per gene/KO: best status, then the metrics in order (descending if True), then input order."""
    ranked = hits.with_columns(rank=pl.col("original_status").replace_strict(STATUS_RANK, return_dtype=pl.Int8))
    columns = ["gene_id", "ko", "rank", *(name for name, _ in metrics)]
    descending = [False, False, True, *(descending for _, descending in metrics)]
    return (ranked.sort(columns, descending=descending, nulls_last=True, maintain_order=True)
            .unique(["gene_id", "ko"], keep="first", maintain_order=True)
            .drop("rank"))


def _kos_column(labels: pl.Series) -> pl.Series:
    """Each cell's KOs as a sorted list, parsing every distinct cell once."""
    return lookup(labels, {label: sorted(parse_kos(label)) for label in labels.unique().to_list()},
                  dtype=pl.List(pl.String))


def _empty_hits() -> pl.DataFrame:
    return pl.DataFrame(schema=HIT_SCHEMA)


def _empty_eggnog_extras() -> pl.DataFrame:
    return pl.DataFrame(schema={"gene_id": pl.String, **{col: pl.String for col in EGGNOG_EXTRA_COLUMNS}})


def _as_hits(frame: pl.DataFrame) -> pl.DataFrame:
    """Select the hit columns, adding nulls for absent fields and retaining integer scores."""
    return frame.select(pl.col(name) if name in frame.columns else pl.lit(None, dtype).alias(name)
                        for name, dtype in HIT_SCHEMA.items())


def _is_empty_input(path: Path) -> bool:
    """An absent or zero-byte table, which a tool reports as no hits."""
    return not path.is_file() or path.stat().st_size == 0


def kofam_hits(tsv_path, heuristic_bitscore_fraction: float = 0.75, heuristic_e_value: float = 1e-5) -> pl.DataFrame:
    """KOfam hits: an explicit assignment wins over the threshold comparison.

    Each hit is judged on its profile's score type ('full' or 'domain'); domain
    profiles never fall back to full-sequence metrics. A heuristically rescued
    hit reports the relaxed cutoffs it was rescued with.
    """
    path = Path(tsv_path).expanduser().resolve()
    if _is_empty_input(path):
        return _empty_hits()
    table = _read_tool_table(path)
    header = table.columns
    missing = {"gene_id", "ko"} - set(header)
    if missing:
        raise ValueError(f"KOfam file '{path}' missing required column(s): {', '.join(sorted(missing))}")
    if table.is_empty():
        return _empty_hits()
    table = _check_gene_ids(table, path, "KOfam")
    table = _parse_numbers(table, ["bit_score", "domain_bit_score", "threshold"], ("e_value", "domain_e_value"))
    table = table.with_columns(
        *(pl.lit("-").alias(name) for name in ("score_type", "definition", "assignment") if name not in header),
        ko=_strip("ko"),
    ).filter(pl.col("ko").str.contains(rf"^{KO_PATTERN}$"))

    kind = _lowered("score_type")
    full, domain = kind == "full", kind == "domain"

    def finite(name):
        return pl.when(pl.col(name).is_finite()).then(pl.col(name).cast(pl.Float64))

    explicit = _lowered("assignment").replace_strict(KOFAM_ASSIGNMENTS, default=None, return_dtype=pl.String)
    hits = table.with_columns(
        selected_bit_score=pl.when(full).then(finite("bit_score")).when(domain).then(finite("domain_bit_score")),
        selected_e_value=pl.when(full).then(finite("e_value")).when(domain).then(finite("domain_e_value")),
        selected_score_type=pl.when(full | domain).then(kind).otherwise(pl.lit("-")),
    ).with_columns(original_status=pl.coalesce(explicit, _threshold_status(pl.col("selected_bit_score"),
                                                                           pl.col("threshold"))))
    hits = _best_hits(hits, [("selected_bit_score", True), ("selected_e_value", False)])

    # A rescued hit reports the relaxed cutoffs; its bit-score cutoff stays
    # missing when the profile threshold is not finite.
    rescued = pl.col("original_status") == HEURISTIC_RESCUED
    threshold = pl.col("threshold")
    relaxed = pl.when(threshold.is_finite()).then(float(heuristic_bitscore_fraction) * threshold).otherwise(None)
    return _as_hits(hits.with_columns(
        _text("score_type"), _text("definition"), _text("assignment"),
        method=pl.lit("kofam"), eggnog_shared_seed_hit=pl.lit(False),
        bit_score_threshold=pl.when(rescued).then(relaxed).otherwise(threshold),
        e_value_threshold=pl.when(rescued).then(pl.lit(float(heuristic_e_value))).otherwise(None),
    ))


def deepkoala_hits(tsv_path) -> pl.DataFrame:
    """DeepKOALA hits: '*'-annotated predictions, or a probability at or above the threshold, pass.

    A two-column name/predict_label table was already filtered by DeepKOALA.
    """
    path = Path(tsv_path).expanduser().resolve()
    if _is_empty_input(path):
        return _empty_hits()
    table = _read_tool_table(path)
    header = table.columns

    def normalise(name):
        return name.lstrip("#").strip().lower()

    upstream_filtered = len(header) == 2 and {"name", "predict_label"} <= set(map(normalise, header))
    table = _named(table, {
        "gene_id": ("name", "gene_id"), "predict_label": ("predict_label", "ko"),
        "deepkoala_probability": ("probability", "score"),
        "deepkoala_threshold": ("threshold",), "deepkoala_annotate": ("annotate",),
    }, legacy={"deepkoala_probability": "deepkoala_score", "deepkoala_threshold": "deepkoala_threshold",
               "deepkoala_annotate": "deepkoala_annotate"}, normalise=normalise)
    if "gene_id" not in table.columns:
        raise ValueError(f"DeepKOALA file '{path}' missing required 'name' or 'gene_id' column")
    if "predict_label" not in table.columns:
        raise ValueError(f"DeepKOALA file '{path}' missing required 'predict_label' or 'ko' column")
    if table.is_empty():
        return _empty_hits()
    table = _parse_numbers(_check_gene_ids(table, path, "DeepKOALA"),
                           ["deepkoala_probability", "deepkoala_threshold"])

    if upstream_filtered:
        status, score_type = pl.lit(THRESHOLD_PASSING), pl.lit("upstream_filtered")
    else:
        starred = (_lowered("deepkoala_annotate").str.contains("*", literal=True)
                   if "deepkoala_annotate" in table.columns
                   else pl.lit(False))
        compared = _threshold_status(pl.col("deepkoala_probability"), pl.col("deepkoala_threshold"))
        status = pl.when(starred).then(pl.lit(THRESHOLD_PASSING)).otherwise(compared)
        score_type = pl.when(starred | (compared != UNKNOWN)).then(pl.lit("probability")).otherwise(pl.lit("-"))
    hits = (table.with_columns(original_status=status, score_type=score_type,
                               ko=_kos_column(table["predict_label"]))
            .explode("ko").drop_nulls("ko"))
    hits = _best_hits(hits, [("deepkoala_probability", True)])
    return _as_hits(hits.with_columns(method=pl.lit("deepkoala"), eggnog_shared_seed_hit=pl.lit(False)))


def _eggnog_layout(path: Path) -> tuple[Optional[str], list[int]]:
    """(header line, indices of the lines to skip) of an emapper table.

    Blank and '##' lines are skipped, and so are other '#' lines except the
    header: the first '#query' / '#gene_id' line, or the first line not
    starting with '#'.
    """
    header, skipped = None, []
    with open_text(path) as handle:
        for index, line in enumerate(handle):
            stripped = line.strip()
            if not stripped or stripped.startswith("##"):
                skipped.append(index)
            elif header is None:
                first_cell = re.sub(r"\s+", "", stripped.split("\t")[0].lower())
                if stripped.startswith("#") and first_cell not in ("#query", "#gene_id"):
                    skipped.append(index)
                    continue
                header = line.rstrip("\r\n")
                skipped.append(index)
            elif stripped.startswith("#"):
                skipped.append(index)
    return header, skipped


def _read_eggnog_table(tsv_path, min_bitscore: float = 60.0, max_evalue: float = 1e-5) -> tuple[pl.DataFrame, pl.DataFrame]:
    """Read eggNOG hits and per-gene supplementary annotations (PFAMs, COG_category, EC, Preferred_name)."""
    path = Path(tsv_path).expanduser().resolve()
    if _is_empty_input(path):
        return _empty_hits(), _empty_eggnog_extras()
    header, skipped = _eggnog_layout(path)
    if header is None:
        raise ValueError(f"eggNOG annotations file contains no valid header: '{path}'")
    columns = [name.lstrip("#").strip() for name in header.split("\t")]
    lowered = [name.lower() for name in columns]
    if not {"query", "gene_id"} & set(lowered) or not {"kegg_ko", "ko"} & set(lowered):
        raise ValueError(
            f"eggNOG annotations file '{path}' missing required identifying ('query'/'gene_id') "
            f"or KO ('kegg_ko'/'ko') column (found columns: {columns})"
        )
    # emapper tables were always decoded leniently (bad bytes replaced, a byte-order mark kept).
    with open_text(path) as handle:
        table = _read_tool_table(handle, header=None, names=columns, skiprows=skipped)
    if table.is_empty():
        return _empty_hits(), _empty_eggnog_extras()
    table = _named(table, {"gene_id": ("query", "gene_id"), "raw_ko": ("kegg_ko", "ko"),
                           "bit_score": ("score",), "e_value": ("evalue",),
                           "eggnog_pfams": ("pfams", "eggnog_pfams"),
                           "eggnog_cog_category": ("cog_category", "eggnog_cog_category"),
                           "eggnog_ec": ("ec", "eggnog_ec"),
                           "eggnog_preferred_name": ("preferred_name", "eggnog_preferred_name")},
                   legacy={"bit_score": "eggnog_bit_score", "e_value": "eggnog_evalue"})
    table = _parse_numbers(_check_gene_ids(table, path, "eggNOG"), ["bit_score"], ("e_value",))

    bit_score, e_value = pl.col("bit_score"), pl.col("e_value")
    known = bit_score.is_finite() & e_value.is_finite()
    passing = (bit_score >= float(min_bitscore)) & (e_value <= float(max_evalue))
    rows = table.with_columns(
        kos=_kos_column(table["raw_ko"]),
        original_status=pl.when(known & passing)
                          .then(pl.lit(THRESHOLD_PASSING))
                          .when(known).then(pl.lit(BELOW_THRESHOLD)).otherwise(pl.lit(UNKNOWN)),
    ).with_row_index("input_row")

    extra_exprs = [
        _text(col) if col in rows.columns else pl.lit("-").alias(col)
        for col in EGGNOG_EXTRA_COLUMNS
    ]
    extras = (
        rows.with_columns(
            *extra_exprs,
            rank=pl.col("original_status").replace_strict(STATUS_RANK, return_dtype=pl.Int8),
        )
        .sort(
            ["gene_id", "rank", "bit_score", "e_value"],
            descending=[False, True, True, False],
            nulls_last=True,
            maintain_order=True,
        )
        .group_by("gene_id", maintain_order=True)
        .agg(
            pl.col(col).filter(pl.col(col) != "-").first().fill_null("-").alias(col)
            for col in EGGNOG_EXTRA_COLUMNS
        )
    )

    rows = rows.with_columns(is_multi=pl.col("kos").list.len() > 1).with_columns(
        source=pl.struct(group=pl.format("en_row{}", "input_row"), is_multi="is_multi", status="original_status"))
    hits = rows.explode("kos").drop_nulls("kos").rename({"kos": "ko"})
    sources = hits.group_by("gene_id", "ko", maintain_order=True).agg(
        eggnog_sources=pl.col("source"), eggnog_shared_seed_hit=pl.col("is_multi").any())
    hits = _best_hits(hits.drop("source", "is_multi"), [("bit_score", True), ("e_value", False)])
    hits = hits.join(sources, on=["gene_id", "ko"], how="left", maintain_order="left")
    hits = _as_hits(hits.with_columns(
        method=pl.lit("eggnog"), score_type=pl.lit("seed_hit"),
        bit_score_threshold=pl.lit(float(min_bitscore)), e_value_threshold=pl.lit(float(max_evalue)),
    ))
    return hits, extras


def eggnog_hits(tsv_path, min_bitscore: float = 60.0, max_evalue: float = 1e-5) -> pl.DataFrame:
    """eggNOG hits; every input row is one seed source of its KOs.

    A row naming several KOs is a multi-KO seed group, narrowed later per gene;
    all sources of a gene/KO are kept for that step.
    """
    return _read_eggnog_table(tsv_path, min_bitscore, max_evalue)[0]


# 2. Decide: the consensus rules for one gene

@dataclass(slots=True)
class GeneAnnotation:
    """One gene's hits and the results filled in by the decision steps.

    `records` are the gene's hits as dictionaries with hit (its row in the
    hits table), gene_id, method, ko, original_status and eggnog_sources
    (eggNOG only).
    """
    gene_id: str
    records: list[dict]
    active_tools: list[str]
    tool_records: dict[str, list[dict]] = field(default_factory=dict)
    confident: dict[str, set[str]] = field(default_factory=dict)
    candidates: dict[str, set[str]] = field(default_factory=dict)
    rescued: dict[str, set[str]] = field(default_factory=dict)
    supporting: dict[str, set[str]] = field(default_factory=dict)
    eggnog_retained: set[str] = field(default_factory=set)
    eggnog_dropped: set[str] = field(default_factory=set)
    narrowed_groups: set = field(default_factory=set)
    unresolved_groups: set = field(default_factory=set)
    accepted_ko: str = "-"
    alternatives: set[str] = field(default_factory=set)
    consensus_level: str = "unannotated"
    evidence: str = "-"


def decide_gene(gene: GeneAnnotation, eggnog_filter_multi="disambiguate", conflict_strategy="multiple") -> None:
    """Categorise the gene's hits, narrow eggNOG seed groups, then apply the consensus rules."""
    _categorize_gene(gene)
    _disambiguate_gene(gene, eggnog_filter_multi)
    _resolve_gene(gene, conflict_strategy)


def _categorize_gene(gene):
    """Index each tool's KOs by status: confident (passing), candidates (below), rescued (KOfam)."""
    gene.tool_records = {tool: [] for tool in gene.active_tools}
    categories = {THRESHOLD_PASSING: gene.confident, BELOW_THRESHOLD: gene.candidates,
                  HEURISTIC_RESCUED: gene.rescued}
    for record in gene.records:
        tool = record["method"]
        if tool not in gene.tool_records:
            continue
        gene.tool_records[tool].append(record)
        category = categories.get(record["original_status"])
        if category is not None:
            category.setdefault(tool, set()).add(record["ko"])
            gene.supporting.setdefault(record["ko"], set()).add(tool)


def _disambiguate_gene(gene, eggnog_filter_multi):
    """Narrow each passing multi-KO eggNOG seed group to the KOs other tools support.

    Groups are narrowed independently: to the KOs other tools call confidently,
    else to their candidates or rescues; a group no other tool supports is
    unresolved and kept whole. With eggnog_filter_multi='none' every group is
    kept whole and none is marked unresolved. A KO named alone by any passing
    row is protected. An eggNOG KO is dropped only when none of its sources
    survives.
    """
    passing = set(gene.confident.get("eggnog", set()))
    if "eggnog" not in gene.active_tools or not passing:
        return
    groups: dict[str, set[str]] = {}
    singleton_support: set[str] = set()
    for record in gene.tool_records.get("eggnog", []):
        for source in record["eggnog_sources"]:
            if source["status"] != THRESHOLD_PASSING:
                continue
            if source["is_multi"]:
                groups.setdefault(source["group"], set()).add(record["ko"])
            else:
                singleton_support.add(record["ko"])

    trusted_other, candidate_other = set(), set()
    for tool in gene.active_tools:
        if tool != "eggnog":
            trusted_other |= gene.confident.get(tool, set())
            candidate_other |= gene.rescued.get(tool, set()) | gene.candidates.get(tool, set())

    retained = (passing - set().union(*groups.values())) | singleton_support
    for group_id, group_kos in groups.items():
        kept = group_kos
        if eggnog_filter_multi == "disambiguate" and len(group_kos) > 1:
            overlap = (group_kos & trusted_other) or (group_kos & candidate_other)
            if overlap:
                kept = overlap
                gene.narrowed_groups.add(group_id)
            else:
                gene.unresolved_groups.add(group_id)
        retained |= kept

    gene.eggnog_retained = passing & retained
    gene.eggnog_dropped = passing - gene.eggnog_retained
    if gene.eggnog_retained:
        gene.confident["eggnog"] = gene.eggnog_retained


def _secondary(gene, tool):
    """A tool's sub-threshold KOs: KOfam's heuristic rescues, others' candidates."""
    if tool not in gene.active_tools:
        return set()
    return (gene.rescued if tool == "kofam" else gene.candidates).get(tool, set())


def _set_decision(gene, selected, alternatives, level, evidence):
    """Only a unique selected KO is accepted; ambiguity stays in alternatives."""
    gene.accepted_ko = next(iter(selected)) if len(selected) == 1 else "-"
    gene.alternatives = set(alternatives)
    # Rescue is a KOfam assignment, even when another tool wins consensus.
    gene.alternatives.update(_secondary(gene, "kofam"))
    if gene.accepted_ko == "-":
        gene.alternatives.update(selected)
    else:
        gene.alternatives.discard(gene.accepted_ko)
    gene.consensus_level = level
    gene.evidence = evidence


def _resolve_gene(gene, conflict_strategy="multiple"):
    """The consensus rules: set the gene's accepted KO, alternatives, consensus level and evidence.

    Without confident calls, KOfam's rescues decide (corroborated by candidates:
    dual_candidate; alone: single_tool), else DeepKOALA and eggNOG candidates
    that agree (dual_candidate), else nothing (unannotated). One confident tool
    gives single_tool, or single_tool_with_candidate when another tool's
    candidate or rescue agrees. With several, KOs every tool calls win
    (unanimous when all active tools call them, else majority), then KOs two
    tools call (majority); otherwise it is a conflict, which the priority
    strategy settles with `CONFLICT_PRIORITY`.
    """
    calls = {tool: gene.confident[tool] for tool in gene.active_tools if tool in gene.confident}
    dropped = gene.eggnog_dropped
    if not calls:
        kofam, deepkoala, eggnog = (_secondary(gene, tool) for tool in TOOLS)
        # Preserve the scientific policy: KOfam rescue takes precedence even
        # when DeepKOALA and eggNOG agree on a different candidate.
        if kofam:
            choices = [
                (kofam & deepkoala & eggnog, "deepkoala(candidate),eggnog(candidate),kofam(rescued)"),
                (kofam & eggnog, "eggnog(candidate),kofam(rescued)"),
                (kofam & deepkoala, "deepkoala(candidate),kofam(rescued)"),
            ]
            for selected, evidence in choices:
                if selected:
                    _set_decision(gene, selected, dropped, "dual_candidate", evidence)
                    return
            _set_decision(gene, kofam, dropped, "single_tool", "kofam(rescued)")
        elif deepkoala & eggnog:
            _set_decision(gene, deepkoala & eggnog, dropped, "dual_candidate",
                          "deepkoala(candidate),eggnog(candidate)")
        else:
            _set_decision(gene, set(), set(), "unannotated", "-")
        return

    if len(calls) == 1:
        tool, selected = next(iter(calls.items()))
        supporters = [
            label for other, label in [
                ("deepkoala", "deepkoala(candidate)"), ("eggnog", "eggnog(candidate)"),
                ("kofam", "kofam(rescued)"),
            ]
            if other != tool and selected & _secondary(gene, other)
        ]
        level = "single_tool_with_candidate" if supporters else "single_tool"
        _set_decision(gene, selected, dropped, level, ",".join([tool] + supporters))
        return

    counts = Counter()
    for kos in calls.values():
        counts.update(kos)
    all_calls = set(counts)
    common = {ko for ko, count in counts.items() if count == len(calls)}
    selected = common or {ko for ko, count in counts.items() if count >= 2}
    if selected:
        level = "unanimous" if common and len(calls) == len(gene.active_tools) else "majority"
        supporters = sorted(tool for tool, kos in calls.items() if kos & selected)
        _set_decision(gene, selected, (all_calls - selected) | dropped, level, ",".join(supporters))
    elif conflict_strategy == "priority":
        tool = next(tool for tool in CONFLICT_PRIORITY if tool in calls)
        _set_decision(gene, calls[tool], all_calls | dropped, "conflict_priority", tool)
    else:
        _set_decision(gene, set(), all_calls | dropped, "conflict", ",".join(sorted(calls)))


def cross_method_status(gene: GeneAnnotation, record: dict) -> str:
    """How one hit relates to the gene's decision (the evidence table's cross_method_status).

    "rescued" means a below-threshold hit that other tools support; it is not
    KOfam's own heuristic_rescued tier, which is reported as such.
    """
    ko, method, status = record["ko"], record["method"], record["original_status"]
    if status == UNKNOWN:
        return UNKNOWN
    if method == "eggnog" and ko in gene.eggnog_dropped:
        return "disambiguated_dropped"
    if ko == gene.accepted_ko:
        if status == HEURISTIC_RESCUED:
            return HEURISTIC_RESCUED
        if status == BELOW_THRESHOLD:
            return "rescued"
        if method == "eggnog" and _has_source(record, gene.narrowed_groups):
            return "disambiguated_retained"
        return "accepted"
    if ko in gene.alternatives:
        if status == HEURISTIC_RESCUED:
            return HEURISTIC_RESCUED
        if status == BELOW_THRESHOLD:
            return "rescued" if supporting_methods(gene, record) else "below_threshold_unrescued"
        if gene.consensus_level.startswith("conflict"):
            return "conflict"
        if method == "eggnog" and _has_source(record, gene.unresolved_groups):
            return "unresolved_multi_ko"
        return "alternative"
    return "below_threshold_unrescued" if status == BELOW_THRESHOLD else "unselected"


def supporting_methods(gene: GeneAnnotation, record: dict) -> set[str]:
    """The other tools that report this hit's KO with a known status."""
    return gene.supporting.get(record["ko"], set()) - {record["method"]}


def _has_source(record, groups):
    """Whether a passing eggNOG source of the hit belongs to one of `groups`."""
    return any(source["group"] in groups and source["status"] == THRESHOLD_PASSING
               for source in record.get("eggnog_sources") or [])


# 3. Summarise: gene and evidence tables (as written text)

def _format_numbers(values: pl.Series, format) -> pl.Series:
    """`format` of each number, called once per distinct value; '-' when missing.

    0.0 and -0.0 are one distinct value (to polars and to a dict), so a zero
    is formatted by its sign.
    """
    distinct = {value: format(value) for value in values.drop_nulls().unique().to_list()}
    frame = pl.DataFrame({"value": values, "text": lookup(values, distinct, dtype=pl.String)})
    value = pl.col("value")
    return frame.select(
        pl.when(value == 0).then(pl.when(1 / value < 0).then(pl.lit(format(-0.0))).otherwise(pl.lit(format(0.0))))
        .otherwise(pl.col("text")).fill_null("-")
    ).to_series().alias(values.name)


def _float_text(values: pl.Series) -> pl.Series:
    """Each number as Python writes it (str), '-' when missing."""
    if values.dtype.is_integer():
        # Keep every integer digit even outside the exact range of Float64.
        return (values.cast(pl.String) + ".0").fill_null("-")
    return _format_numbers(values, str)


def _short_float_text(values: pl.Series) -> pl.Series:
    """Each number with 6 significant digits, '-' when missing or infinite."""
    return _format_numbers(values, lambda value: f"{value:.6g}" if math.isfinite(value) else "-")


def _with_metric_text(hits: pl.DataFrame, columns: list[str]) -> pl.DataFrame:
    """Add the two text forms `_metric` writes for each column: `<column>:alone` and `<column>:in_list`.

    The gene table has always written a gene's only hit in full (Python's
    str) but each value in a 'KO:value' list with 6 significant digits. Text
    columns are written as they are in both forms.
    """
    def forms(name):
        if hits[name].dtype == pl.String:
            return hits[name], hits[name]
        return _float_text(hits[name]), _short_float_text(hits[name])

    return hits.with_columns(
        column.alias(f"{name}:{form}") for name in columns for form, column in zip(("alone", "in_list"), forms(name)))


def _metric(name: str) -> pl.Expr:
    """A tool's metric for a gene: its only hit's value, else 'KO:value' pairs in KO order."""
    pairs = pl.concat_str("ko", pl.lit(":"), pl.col(f"{name}:in_list")).sort_by("ko").str.join(",")
    return pl.when(pl.len() == 1).then(pl.col(f"{name}:alone").first()).otherwise(pairs)


def _sorted_kos(condition: pl.Expr = pl.lit(True)) -> pl.Expr:
    """The group's KOs (those meeting `condition`) sorted and comma-separated; '-' when none."""
    kos = pl.col("ko").filter(condition).sort().str.join(",")
    return pl.when(kos == "").then(pl.lit("-")).otherwise(kos)


def _tool_summaries(tool_hits: dict[str, pl.DataFrame]) -> list[pl.DataFrame]:
    """Per gene, each tool's KOs and metrics.

    KOfam reports its passing and rescued hits, with the score its profile
    type selects; DeepKOALA and eggNOG their passing and below-threshold hits
    (eggNOG's passing KOs, after disambiguation, come from the decisions).
    """
    empty = _empty_hits()

    def grouped_hits(tool, statuses, metrics):
        # Use each tool's own metric types before concatenation widens them.
        selected = tool_hits.get(tool, empty).filter(pl.col("original_status").is_in(statuses))
        return _with_metric_text(selected, metrics).group_by("gene_id", maintain_order=True)

    kofam = grouped_hits("kofam", [THRESHOLD_PASSING, HEURISTIC_RESCUED],
                         ["selected_bit_score", "selected_e_value", "assignment", "threshold"]).agg(
        kofam_ko=_sorted_kos(),
        # The score types have always been listed in KO order without KO prefixes.
        kofam_score_type=pl.col("selected_score_type").sort_by("ko").str.join(","),
        kofam_bit_score=_metric("selected_bit_score"),
        kofam_evalue=_metric("selected_e_value"),
        kofam_assignment=_metric("assignment"),
        kofam_threshold=_metric("threshold"))
    deepkoala = grouped_hits("deepkoala", [THRESHOLD_PASSING, BELOW_THRESHOLD],
                             ["deepkoala_probability", "deepkoala_threshold"]).agg(
        deepkoala_ko=_sorted_kos(pl.col("original_status") == THRESHOLD_PASSING),
        deepkoala_candidate_ko=_sorted_kos(),
        deepkoala_score=_metric("deepkoala_probability"),
        deepkoala_threshold=_metric("deepkoala_threshold"))
    eggnog = grouped_hits("eggnog", [THRESHOLD_PASSING, BELOW_THRESHOLD], ["bit_score", "e_value"]).agg(
        eggnog_candidate_ko=_sorted_kos(),
        eggnog_bit_score=_metric("bit_score"),
        eggnog_evalue=_metric("e_value"))
    return [kofam, deepkoala, eggnog]


def _gene_summary(
    decisions: pl.DataFrame,
    tool_hits: dict[str, pl.DataFrame],
    eggnog_extras: Optional[pl.DataFrame] = None,
) -> pl.DataFrame:
    """The gene table: each gene's decision with every tool's KOs and metrics ('-' when a tool has none)."""
    summary = decisions
    for tool_summary in _tool_summaries(tool_hits):
        summary = summary.join(tool_summary, on="gene_id", how="left", maintain_order="left")
    summary = summary.join(
        eggnog_extras if eggnog_extras is not None else _empty_eggnog_extras(),
        on="gene_id",
        how="left",
        maintain_order="left",
    )
    return summary.select(pl.col(name).fill_null("-") for name in SUMMARY_COLUMNS)


def _evidence_text(hits: pl.DataFrame) -> pl.DataFrame:
    """Format one tool's evidence while its numeric columns retain their input types."""
    evidence = hits.select(name for name in EVIDENCE_COLUMNS if name in hits.columns)
    return evidence.with_columns(
        *(_float_text(hits[name]).alias(name) for name, dtype in HIT_SCHEMA.items()
          if dtype == pl.Float64 and name in EVIDENCE_COLUMNS),
        eggnog_shared_seed_hit=pl.col("eggnog_shared_seed_hit").cast(pl.String).str.to_titlecase(),
    )


def _dbcan_overview(dbcan_tsv, fasta_ids: Optional[list[str]]) -> pl.DataFrame:
    """Read the dbCAN overview and check complete coverage when a FASTA was supplied."""
    overview = read_summary_table(dbcan_tsv)
    if fasta_ids is not None:
        inventory = set(fasta_ids)
        absent = overview.filter(~pl.col("gene_id").is_in(inventory))
        if absent.height:
            raise ValueError(f"dbCAN gene ID {absent['gene_id'][0]!r} is absent from the protein FASTA")
        # A partial overview would make unsearched genes look like genes without hits.
        if overview.height != len(inventory):
            raise ValueError(f"dbCAN overview covers {overview.height} of {len(inventory)} "
                             "protein FASTA genes; rerun dbCAN on this FASTA")
    return overview


def _add_dbcan_summary(summary: pl.DataFrame, overview: pl.DataFrame) -> pl.DataFrame:
    """Attach dbCAN columns, filling defaults for genes missing from the overview."""
    by_gene = summary.join(overview, on="gene_id", how="left", maintain_order="left")
    return by_gene.with_columns(pl.col(name).fill_null("0" if name == "dbcan_tools_count" else "-")
                                for name in DBCAN_SUMMARY_COLUMNS)


def _dbcan_evidence(dbcan_evidence_tsv, overview: pl.DataFrame, summary: pl.DataFrame) -> pl.DataFrame:
    """dbCAN domain evidence as supplementary evidence rows (text as read).

    Each row carries its gene's consensus level. The evidence must come from the
    same dbCAN run as the overview: each gene's methods must match.
    """
    domains = read_evidence_table(dbcan_evidence_tsv, overview["gene_id"])
    rows = domains.rename(COMBINED_EVIDENCE_NAMES).with_columns(
        method=pl.lit("dbcan"), dbcan_method=pl.col("method"), ko=pl.lit("-"),
        dbcan_feature_type=pl.col("method").replace_strict(DBCAN_FEATURE_TYPES),
        original_status=pl.lit(THRESHOLD_PASSING), cross_method_status=pl.lit("supplementary"),
        supporting_methods=pl.lit("-"),
    ).join(summary.select("gene_id", "consensus_level"), on="gene_id", how="left", maintain_order="left")

    found = rows.group_by("gene_id").agg(found=pl.col("dbcan_method").unique().sort().str.join(";"))
    compared = overview.join(found, on="gene_id", how="left", maintain_order="left")
    disagreeing = compared.filter(pl.col("found").fill_null("-") != pl.col("dbcan_methods"))
    if disagreeing.height:
        raise ValueError(f"dbCAN evidence and overview disagree on methods for {disagreeing['gene_id'][0]!r}")
    return rows.select(pl.col(name) if name in rows.columns else pl.lit(None, pl.String).alias(name)
                       for name in [*EVIDENCE_COLUMNS, *DBCAN_EVIDENCE_COLUMNS])


# The pipeline

def _kofam_definitions(hits: pl.DataFrame) -> dict[str, str]:
    """KO -> the definition KOfam hits carried (the last hit of a KO wins); backs up the ko_list."""
    kofam = hits.filter((pl.col("method") == "kofam") & (pl.col("definition") != "-"))
    return dict(zip(kofam["ko"].to_list(), kofam["definition"].to_list()))


def _decide_genes(hits, gene_ids, active_tools, eggnog_filter_multi, conflict_strategy, master_definitions):
    """Return one decision per gene and one cross-method status per input hit."""
    evidence_definitions = _kofam_definitions(hits)
    # Keep inventory order (including genes without hits) and input hit order within each gene.
    inventory = pl.DataFrame({"gene_id": gene_ids}, schema={"gene_id": pl.String})
    ordered = inventory.join(hits.drop("definition"), on="gene_id", how="left", maintain_order="left_right")

    groups = groupby(ordered.iter_rows(named=True), key=itemgetter("gene_id"))
    # Flush output rows to typed columns in batches, keeping each gene's hits together.
    batch_size = 8192
    decision_tables, status_tables = [], []
    while True:
        decisions, statuses = _decide_batch(
            islice(groups, batch_size), active_tools, eggnog_filter_multi, conflict_strategy,
            master_definitions, evidence_definitions)
        decision_tables.append(decisions)
        status_tables.append(statuses)
        if decisions.height < batch_size:
            break
    return pl.concat(decision_tables), pl.concat(status_tables)


def _decide_batch(groups, active_tools, eggnog_filter_multi, conflict_strategy, master_definitions,
                  evidence_definitions):
    """Resolve whole genes and convert the batch of decision and status rows to columns."""
    decisions, statuses = [], []
    for gene_id, rows in groups:
        records = [row for row in rows if row["hit"] is not None]
        gene = GeneAnnotation(gene_id, records, active_tools)
        decide_gene(gene, eggnog_filter_multi, conflict_strategy)
        accepted = {gene.accepted_ko} - {"-"}
        decisions.append((
            gene_id, gene.accepted_ko, format_kos(gene.alternatives),
            resolve_definition_for_kos(accepted, master_definitions, evidence_definitions),
            resolve_definition_for_kos(gene.alternatives, master_definitions, evidence_definitions),
            gene.consensus_level, gene.evidence, format_kos(gene.eggnog_retained),
        ))
        for record in gene.records:
            statuses.append((record["hit"], cross_method_status(gene, record),
                             ",".join(sorted(supporting_methods(gene, record))) or "-", gene.consensus_level))
    decisions = pl.DataFrame(decisions, orient="row", schema=dict.fromkeys([
        "gene_id", "accepted_ko", "alternative_kos", "definition", "alternative_definition",
        "consensus_level", "evidence", "eggnog_ko"], pl.String))
    statuses = pl.DataFrame(statuses, orient="row", schema={
        "hit": pl.UInt32, "cross_method_status": pl.String, "supporting_methods": pl.String,
        "consensus_level": pl.String})
    return decisions, statuses


def _check_parameters(*, eggnog_filter_multi, conflict_strategy, eggnog_min_bitscore, eggnog_max_evalue,
                      heuristic_bitscore_fraction, heuristic_e_value, dbcan_tsv, dbcan_evidence_tsv, inputs):
    """Reject invalid options and missing input files before reading anything."""
    if conflict_strategy not in {"multiple", "priority"}:
        raise ValueError("conflict_strategy must be 'multiple' or 'priority'")
    if eggnog_filter_multi not in {"disambiguate", "none"}:
        raise ValueError("eggnog_filter_multi must be 'disambiguate' or 'none'")
    if dbcan_evidence_tsv is not None and dbcan_tsv is None:
        raise ValueError("dbCAN evidence requires a dbCAN overview table")
    numbers = {"eggnog_min_bitscore": eggnog_min_bitscore, "eggnog_max_evalue": eggnog_max_evalue,
               "heuristic_bitscore_fraction": heuristic_bitscore_fraction, "heuristic_e_value": heuristic_e_value}
    for name, value in numbers.items():
        try:
            finite = math.isfinite(value)
        except (TypeError, OverflowError) as exc:
            raise ValueError(f"{name} must be a finite number") from exc
        if not finite:
            raise ValueError(f"{name} must be a finite number")
    if eggnog_min_bitscore < 0:
        raise ValueError("eggnog_min_bitscore must be nonnegative")
    if eggnog_max_evalue < 0 or heuristic_e_value < 0:
        raise ValueError("E-value cutoffs must be nonnegative")
    if not 0 <= heuristic_bitscore_fraction <= 1:
        raise ValueError("heuristic_bitscore_fraction must be within [0, 1]")
    for name, path in inputs.items():
        if path is not None:
            resolved = Path(path).expanduser().resolve()
            if not resolved.is_file():
                raise FileNotFoundError(
                    f"Supplied {name} file does not exist or is not a regular file: '{path}' (resolved: '{resolved}')"
                )


def _ko_list(database_dir) -> Optional[Path]:
    """The KOfam ko_list in a database directory (kofam/ko_list, else ko_list), if any."""
    if not database_dir:
        return None
    directory = Path(database_dir).expanduser().resolve()
    return next((path for path in (directory / "kofam" / "ko_list", directory / "ko_list") if path.is_file()), None)


def _append_new(gene_ids: list[str], candidates) -> None:
    """Append the candidates not yet in `gene_ids`, in their order."""
    known = set(gene_ids)
    gene_ids.extend(gene_id for gene_id in candidates if gene_id not in known)


def integrate_annotations(
    protein_fasta: Optional[Union[str, Path]] = None,
    kofam_tsv: Optional[Union[str, Path]] = None,
    deepkoala_tsv: Optional[Union[str, Path]] = None,
    eggnog_tsv: Optional[Union[str, Path]] = None,
    output_tsv: Optional[Union[str, Path]] = None,
    evidence_tsv: Optional[Union[str, Path]] = None,
    database_dir: Optional[Union[str, Path]] = None,
    eggnog_min_bitscore: float = 60.0, eggnog_max_evalue: float = 1e-5,
    eggnog_filter_multi: str = "disambiguate", conflict_strategy: str = "multiple",
    heuristic_bitscore_fraction: float = 0.75, heuristic_e_value: float = 1e-5,
    dbcan_tsv: Optional[Union[str, Path]] = None,
    dbcan_evidence_tsv: Optional[Union[str, Path]] = None,
) -> Integration:
    """Integrate the tools' tables; write the gene and evidence tables when paths are given.

    Genes are listed in FASTA order. Genes only the tool tables name follow,
    sorted by ID within each tool (KOfam's, then DeepKOALA's, then eggNOG's),
    then genes only the dbCAN overview names. The evidence table is sorted by
    gene, KO and method, and defaults to kolach_evidence.tsv beside `output_tsv`.
    """
    _check_parameters(
        eggnog_filter_multi=eggnog_filter_multi, conflict_strategy=conflict_strategy,
        eggnog_min_bitscore=eggnog_min_bitscore, eggnog_max_evalue=eggnog_max_evalue,
        heuristic_bitscore_fraction=heuristic_bitscore_fraction, heuristic_e_value=heuristic_e_value,
        dbcan_tsv=dbcan_tsv, dbcan_evidence_tsv=dbcan_evidence_tsv,
        inputs={"protein_fasta": protein_fasta, "kofam_tsv": kofam_tsv, "deepkoala_tsv": deepkoala_tsv,
                "eggnog_tsv": eggnog_tsv})

    # 1. Read: the hits of every tool given, and the genes.
    tool_hits = {}
    eggnog_extras = None
    if kofam_tsv is not None:
        tool_hits["kofam"] = kofam_hits(kofam_tsv, heuristic_bitscore_fraction, heuristic_e_value)
    if deepkoala_tsv is not None:
        tool_hits["deepkoala"] = deepkoala_hits(deepkoala_tsv)
    if eggnog_tsv is not None:
        tool_hits["eggnog"], eggnog_extras = _read_eggnog_table(eggnog_tsv, eggnog_min_bitscore, eggnog_max_evalue)
    active_tools = list(tool_hits)
    tables = list(tool_hits.values()) or [_empty_hits()]
    decision_columns = ["gene_id", "ko", "method", "original_status", "eggnog_sources", "definition"]
    hits = pl.concat([table.select(decision_columns) for table in tables]).with_row_index("hit")

    fasta_ids = read_fasta_ids(protein_fasta) if protein_fasta is not None else None
    gene_ids = list(fasta_ids or [])
    _append_new(gene_ids, hits["gene_id"].unique(maintain_order=True).to_list())
    dbcan = _dbcan_overview(dbcan_tsv, fasta_ids) if dbcan_tsv is not None else None
    if dbcan is not None:
        _append_new(gene_ids, dbcan["gene_id"].to_list())

    # 2. Decide, gene by gene.
    decisions, statuses = _decide_genes(hits, gene_ids, active_tools, eggnog_filter_multi, conflict_strategy,
                                        load_ko_definitions(_ko_list(database_dir)))

    # 3. Summarise: the gene table, and every hit with its cross-method status.
    summary = _gene_summary(decisions, tool_hits, eggnog_extras)
    # Use the same tool and row order as the decision table when assigning hit IDs.
    evidence = pl.concat([_evidence_text(table) for table in tables]).with_row_index("hit")
    evidence = evidence.join(statuses, on="hit", how="left").select(EVIDENCE_COLUMNS)
    if dbcan is not None:
        summary = _add_dbcan_summary(summary, dbcan)
    if dbcan_evidence_tsv is not None:
        evidence = pl.concat([evidence, _dbcan_evidence(dbcan_evidence_tsv, dbcan, summary)], how="diagonal")
    evidence = evidence.sort("gene_id", "ko", "method", maintain_order=True).with_columns(pl.all().fill_null("-"))

    # 4. Write.
    write_tables(summary, evidence, output_tsv, evidence_tsv)
    return Integration(summary, evidence)


def write_tables(summary: pl.DataFrame, evidence: pl.DataFrame, output_tsv=None, evidence_tsv=None) -> None:
    """Write the gene table and the evidence table (by default kolach_evidence.tsv beside it)."""
    summary_path = Path(output_tsv).expanduser().resolve() if output_tsv else None
    if summary_path and evidence_tsv is None:
        evidence_tsv = summary_path.with_name("kolach_evidence.tsv")
    evidence_path = Path(evidence_tsv).expanduser().resolve() if evidence_tsv else None
    if summary_path and evidence_path:
        if summary_path == evidence_path or (
            summary_path.exists() and evidence_path.exists() and summary_path.samefile(evidence_path)
        ):
            raise ValueError("Summary and evidence must be written to different files")
    for frame, path in [(summary, summary_path), (evidence, evidence_path)]:
        if path:
            path.parent.mkdir(parents=True, exist_ok=True)
            write_text_table(frame, path)
