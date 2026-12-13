"""Reading and writing ordinary delimited tables with polars.

Kolach's TSV readers have always kept every cell as literal text (`001`, `NA`,
`None` and empty strings survive) and rejected tables whose structure is
ambiguous: missing or duplicate column names, and records with too few or too
many fields. polars alone would rename duplicate columns, pad short rows and
keep blank lines, so a table is read in two passes:

1. `scan_table` streams the file through `csv.reader` once, keeping only the
   header and counts. It sees logical records, so quoted delimiters and quoted
   newlines are handled, and it checks the width of every record even when the
   caller later selects only a few columns.
2. `parse_table` parses the selected columns with polars' reader, keeping every
   value a string (`pl.String`, never null).

With quoting off, polars splits lines exactly as the csv module does unless a
field starts with a quote, or the file has blank lines, NUL bytes or bare-CR
line endings; Kolach's own tables have none of these. Such a file is read from
the csv module's records instead, so the values are always the csv module's.
(polars' quote-aware mode is not used: on well-formed quoted fields it differs
from the csv module, for example after a closing quote.)

Rows are identified by position (polars has no index): `raise_first_problem`
passes the failing row's position to its message builder. Row order is part
of every output contract, hence `maintain_order=True` on unique, group_by and
sort throughout. The helpers `strip`, `lookup`, `repeated_rows` and
`require_columns` keep the csv-module code's semantics (Python whitespace,
missing keys, first-seen duplicates, KeyError) where polars' own differ.
"""

from collections import Counter
import csv
from dataclasses import dataclass
import gzip
import inspect
from pathlib import Path
import re
from typing import Callable, Iterable, Optional

import polars as pl

# Polars 1.43 inverted and renamed the option. Preserve literal empty fields.
_EMPTY_FIELDS = ({"empty_string_is_null": False} if "empty_string_is_null" in inspect.signature(pl.read_csv).parameters
                 else {"missing_utf8_is_empty_string": True})


@dataclass(frozen=True)
class TableShape:
    """What the structural pass learnt about a table.

    `header` is the first line's fields: None for an empty file and [] when the
    first line is blank. `records` counts data records (blank lines are not
    records, as in `csv.DictReader`), `bad_width` is the number of records whose
    field count differs from the header's, and `blank_lines` the number of blank
    lines after the header.
    """

    header: Optional[list[str]]
    records: int
    bad_width: int
    blank_lines: int = 0

    @property
    def duplicate_columns(self) -> bool:
        return self.header is not None and len(set(self.header)) != len(self.header)


def scan_table(path, *, sep: str = "\t", encoding: str = "utf-8-sig") -> TableShape:
    """Stream the table once with `csv.reader`, without retaining its rows."""
    header, records, bad_width, blank_lines = None, 0, 0, 0
    with open_text(path, encoding=encoding, errors="strict", newline="") as handle:
        reader = csv.reader(handle, delimiter=sep)
        # As in csv.DictReader, the first line is the header even when blank
        # (which leaves the table without column names).
        header = next(reader, None)
        # Counting field counts in C keeps this pass cheap; width 0 is a blank line.
        widths = Counter(map(len, reader))
    if header is not None:
        blank_lines = widths.pop(0, 0)
        records = sum(widths.values())
        bad_width = records - widths.get(len(header), 0)
    return TableShape(header, records, bad_width, blank_lines)


def parse_table(path, shape: TableShape, *, columns: Optional[Iterable[str]] = None, sep: str = "\t",
                encoding: str = "utf-8-sig") -> pl.DataFrame:
    """Parse a table that `scan_table` found well formed; every value stays a string.

    `columns` selects columns by their raw header names (default: all, in file
    order). Columns are selected by position and named from the scanned header,
    because polars would rename a duplicate header name.
    """
    if shape.header is None:
        raise ValueError(f"No header in {path}")
    selected = list(shape.header if columns is None else columns)
    if len(set(selected)) != len(selected):
        raise ValueError(f"Columns selected more than once from {path}: {selected}")
    positions = [shape.header.index(column) for column in selected]
    if not shape.records:
        return pl.DataFrame({name: pl.Series([], dtype=pl.String) for name in selected})
    if shape.blank_lines or _is_gzip(path) or _csv_records_needed(path, sep):
        return _parse_with_csv(path, positions, selected, sep, encoding)
    frame = pl.read_csv(path, separator=sep, has_header=True, columns=sorted(positions), infer_schema=False,
                        quote_char=None, encoding="utf8", **_EMPTY_FIELDS)
    if frame.height != shape.records:  # not expected; the csv module's records are the reference
        return _parse_with_csv(path, positions, selected, sep, encoding)
    # polars returns the selected columns in file order.
    # Built from a dict: polars would rename an empty name given as a Series name.
    by_position = dict(zip(sorted(positions), frame.get_columns()))
    return pl.DataFrame({name: by_position[position] for name, position in zip(selected, positions)})


def _csv_records_needed(path, sep: str = "\t") -> bool:
    """Whether a field starts with a quote, or the file has a NUL byte or a bare-CR line ending.

    The csv module gives a quote its meaning only at the start of a field (a
    quote inside a field is literal, as in polars with quoting off). polars
    ends a field at NUL and does not treat a bare CR as a line ending. Blank
    lines, the other reason to read csv records, are counted by `scan_table`.
    """
    # A quote after a delimiter or a line start, the latter optionally after a BOM.
    field_quote = re.compile(rb"[" + re.escape(sep.encode()) + rb'\n](?:\xef\xbb\xbf)?"')
    with open(path, "rb") as handle:
        # The file starts like a line. Later windows start with the previous chunk's
        # last bytes, so a quote or CR at a chunk boundary sees its neighbours.
        previous = b"\n"
        while chunk := handle.read(1 << 22):
            window = previous + chunk
            # Cheap byte searches first; the regular expression runs only where a quote occurs.
            if b"\x00" in chunk or (b'"' in window and field_quote.search(window)):
                return True
            # Every CR must start a CRLF; a CR ending this window is checked with the next one.
            complete = window[:-1] if window.endswith(b"\r") else window
            if complete.count(b"\r") != complete.count(b"\r\n"):
                return True
            previous = window[-4:]
    return previous.endswith(b"\r")


def _parse_with_csv(path, positions, selected, sep, encoding) -> pl.DataFrame:
    """The selected columns of the csv module's records, for the inputs polars tokenises differently."""
    values = [[] for _ in positions]
    with open_text(path, encoding=encoding, errors="strict", newline="") as handle:
        reader = csv.reader(handle, delimiter=sep)
        next(reader)  # the header
        for record in reader:
            if record:  # not a blank line
                for column, position in zip(values, positions):
                    column.append(record[position])
    return pl.DataFrame({name: pl.Series(column, dtype=pl.String) for name, column in zip(selected, values)})


def read_table(path, *, required: Iterable[str] = (), columns: Optional[Iterable[str]] = None,
               sep: str = "\t", encoding: str = "utf-8-sig") -> pl.DataFrame:
    """Read a complete, literal-text table, rejecting ambiguous structure.

    Raises ValueError, with the messages of Kolach's original TSV reader, for
    an empty file, duplicate column names or records of the wrong width; and
    for `required` or selected `columns` absent from the header.
    """
    shape = scan_table(path, sep=sep, encoding=encoding)
    check_shape(shape, path, sep=sep)
    missing = [column for column in (*required, *(columns or ())) if column not in shape.header]
    if missing:
        raise ValueError(f"Missing required column(s) in {path}: {', '.join(dict.fromkeys(missing))}")
    return parse_table(path, shape, columns=columns, sep=sep, encoding=encoding)


def check_shape(shape: TableShape, path, *, sep: str = "\t") -> None:
    """The structural checks of Kolach's original TSV reader, in its order."""
    if not shape.header or shape.duplicate_columns:
        raise ValueError(f"Missing or duplicate column names in {path}")
    if shape.bad_width:
        kind = "TSV" if sep == "\t" else "CSV" if sep == "," else "delimited"
        raise ValueError(f"A row has the wrong number of {kind} fields in {path}")


def _is_gzip(path) -> bool:
    return Path(path).suffix.lower() in (".gz", ".gzip")


def open_text(path, *, encoding: str = "utf-8", errors: str = "replace", newline=None):
    """A text handle on a file, decompressing it when it is named .gz or .gzip."""
    opener = gzip.open if _is_gzip(path) else open
    return opener(path, "rt", encoding=encoding, errors=errors, newline=newline)


def write_table(frame: pl.DataFrame, destination, *, columns: Optional[list[str]] = None, sep: str = "\t",
                lineterminator: str = "\n", na_rep: str = "", float_format: Callable = repr) -> None:
    """Write `frame` to a path or an open text handle through `csv.writer`.

    The csv module does the quoting, as for every historical Kolach table.
    Floats are written with `float_format` (called with each Python float), and
    nulls as `na_rep`; other values with `str`. NaN is a float, not a null, so
    it is written by `float_format` ('nan' with repr), as the original writers
    did.
    """
    if isinstance(destination, (str, Path)):
        with open(destination, "w", encoding="utf-8", newline="") as handle:
            write_table(frame, handle, columns=columns, sep=sep, lineterminator=lineterminator,
                        na_rep=na_rep, float_format=float_format)
        return
    columns = list(frame.columns if columns is None else columns)
    texts = [_column_text(frame[column], na_rep, float_format) for column in columns]
    writer = csv.writer(destination, delimiter=sep, lineterminator=lineterminator)
    writer.writerow(columns)
    writer.writerows(zip(*texts))


def write_text_table(frame: pl.DataFrame, destination) -> None:
    """Write integration's formatted strings as TSV, leaving empty cells unquoted.

    In a single-column table an empty cell needs quotes to distinguish it
    from a blank line. Polars already quotes empty strings.
    """
    cells = pl.all()
    if frame.width == 1:
        frame = frame.with_columns(cells.fill_null(""))
    else:
        frame = frame.with_columns(pl.when(cells != "").then(cells))
    options = dict(separator="\t", line_terminator="\n", quote_style="necessary", null_value="")
    if isinstance(destination, (str, Path)) and _is_gzip(destination):
        with gzip.open(destination, "wb") as handle:
            frame.write_csv(handle, **options)
    else:
        frame.write_csv(destination, **options)


def _column_text(values: pl.Series, na_rep: str, float_format: Callable) -> list:
    formatter = float_format if values.dtype.is_float() else str
    return [na_rep if value is None else formatter(value) for value in values.to_list()]


def raise_first_problem(checks: list[tuple[pl.Series, Callable[[int], str]]]) -> None:
    """Raise ValueError for the first row that fails any check.

    `checks` are (failing-rows mask, message builder) pairs in the order a
    row-by-row loop would apply them, so the error is the one that loop would
    have raised: the earliest failing row, and for it the first failing check.
    The message builder receives that row's position.
    """
    first = None
    for mask, message in checks:
        failing = mask.arg_true()
        if len(failing) and (first is None or failing[0] < first[0]):
            first = (failing[0], message)
    if first is not None:
        raise ValueError(first[1](first[0]))


def parse_distinct(values: pl.Series, parse: Callable) -> tuple[dict, dict]:
    """Parse each distinct value once: ({value: result} for successes, {value: error} for failures).

    Callers report the first failing row with `raise_first_problem`, using the
    parser's own error message.
    """
    parsed = unique_values(values, parse)
    errors = {value: result for value, result in parsed.items() if isinstance(result, ValueError)}
    results = {value: result for value, result in parsed.items() if value not in errors}
    return results, errors


def unique_values(values: pl.Series, parse: Callable) -> dict:
    """{value: parse(value)} for each distinct value, in order of first appearance.

    Domain parsers then run once per distinct value. A parser error is stored
    in place of the result so that callers can report the first failing row.
    """
    parsed = {}
    for value in values.unique(maintain_order=True).to_list():
        try:
            parsed[value] = parse(value)
        except ValueError as error:
            parsed[value] = error
    return parsed


# The characters Python's str.strip removes; polars' strip_chars() default differs (\x1c-\x1f).
PYTHON_WHITESPACE = (" \t\n\v\f\r\x1c\x1d\x1e\x1f\x85\xa0\u1680"
                     "\u2000\u2001\u2002\u2003\u2004\u2005\u2006\u2007\u2008\u2009\u200a"
                     "\u2028\u2029\u202f\u205f\u3000")


def strip(values: pl.Series) -> pl.Series:
    """Python's `str.strip` of each value (polars' own strip uses a different whitespace set)."""
    return lookup(values, {value: value.strip() for value in values.unique().to_list() if value is not None})


def repeated_rows(*columns: pl.Series) -> pl.Series:
    """True for each row whose combination of values appeared in an earlier row."""
    return ~pl.DataFrame({str(index): column for index, column in enumerate(columns)}).select(
        pl.struct(pl.all()).is_first_distinct()).to_series()


def require_columns(frame: pl.DataFrame, columns) -> None:
    """Raise KeyError for the first absent column, as the original row-by-row readers did on its first use.

    The bare KeyError is kept for compatibility: `kolach specialise` reports
    KeyError as a clean error, and tests compare the exception type.
    """
    for column in columns:
        if column not in frame.columns:
            raise KeyError(column)


def lookup(values: pl.Series, mapping: dict, *, dtype=None) -> pl.Series:
    """Each value looked up in `mapping` (a Python dict); a value it lacks becomes null.

    (Unlike polars' `Series.replace`, which keeps unmapped values.)
    """
    if not mapping:
        return pl.Series(values.name, [None] * len(values), dtype=dtype or values.dtype)
    return values.replace_strict(mapping, default=None, return_dtype=dtype)


def write_records(rows: list[dict], destination, columns: list[str], *, lineterminator: str = "\n",
                  sep: str = "\t") -> None:
    """Write result records from domain logic (dictionaries) to a path or open text handle.

    These are per-genome or per-hit results built in Python, not tables read
    with polars, so they are written with csv.DictWriter as before: each value
    keeps its own text (an int stays an int beside floats, NaN is 'nan', None
    is empty) and a key outside `columns` is an error.
    """
    if isinstance(destination, (str, Path)):
        with open(destination, "w", encoding="utf-8", newline="") as handle:
            write_records(rows, handle, columns, lineterminator=lineterminator, sep=sep)
        return
    writer = csv.DictWriter(destination, fieldnames=columns, delimiter=sep, lineterminator=lineterminator)
    writer.writeheader()
    writer.writerows(rows)
