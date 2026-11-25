"""Reading and writing ordinary delimited tables with pandas.

Kolach's TSV readers have always kept every cell as literal text (`001`, `NA`,
`None` and empty strings survive) and rejected tables whose structure is
ambiguous: missing or duplicate column names, and records with too few or too
many fields. pandas alone would rename duplicate columns, pad short rows and
drop whitespace-only lines, so a table is read in two passes:

1. `scan_table` streams the file through `csv.reader` once, keeping only the
   header and counts. It sees logical records, so quoted delimiters and quoted
   newlines are handled, and it checks the width of every record even when the
   caller later selects only a few columns.
2. `parse_table` parses the selected columns with pandas' C parser, keeping
   every value a string.

pandas' tokeniser differs from the csv module on a few inputs no Kolach tool
writes: NUL bytes, bare-CR line endings, whitespace-only lines in one-column
tables and unterminated quotes. Files with NUL bytes or bare CRs, and any file
for which pandas finds a different number of records, are read from the csv
module's records instead.

Result records produced by domain logic are written with `csv.DictWriter`
(`write_records`), exactly as before; DataFrames with `write_table`.
"""

from collections import Counter
import csv
from dataclasses import dataclass
from pathlib import Path
import re
from typing import Callable, Iterable, Optional

import pandas as pd


@dataclass(frozen=True)
class TableShape:
    """What the structural pass learnt about a table.

    `header` is the first line's fields: None for an empty file and [] when the
    first line is blank. `records` counts data records (blank lines are not
    records, as in `csv.DictReader`), and
    `bad_width` is the number of records whose field count differs from the
    header's.
    """

    header: Optional[list[str]]
    records: int
    bad_width: int

    @property
    def duplicate_columns(self) -> bool:
        return self.header is not None and len(set(self.header)) != len(self.header)


def scan_table(path, *, sep: str = "\t", encoding: str = "utf-8-sig") -> TableShape:
    """Stream the table once with `csv.reader`, without retaining its rows."""
    header, records, bad_width = None, 0, 0
    with open(path, encoding=encoding, newline="") as handle:
        reader = csv.reader(handle, delimiter=sep)
        # As in csv.DictReader, the first line is the header even when blank
        # (which leaves the table without column names).
        header = next(reader, None)
        # Counting field counts in C keeps this pass cheap; width 0 is a blank line.
        widths = Counter(map(len, reader))
    if header is not None:
        widths.pop(0, None)
        records = sum(widths.values())
        bad_width = records - widths.get(len(header), 0)
    return TableShape(header, records, bad_width)


def parse_table(path, shape: TableShape, *, columns: Optional[Iterable[str]] = None, sep: str = "\t",
                encoding: str = "utf-8-sig") -> pd.DataFrame:
    """Parse a table that `scan_table` found well formed; every value stays a string.

    `columns` selects columns by their raw header names (default: all, in file
    order). Columns are selected by position, because pandas would rename an
    empty header name.
    """
    if shape.header is None:
        raise ValueError(f"No header in {path}")
    selected = list(shape.header if columns is None else columns)
    positions = [shape.header.index(column) for column in selected]
    frame = None
    if not _csv_records_needed(path):
        try:
            frame = pd.read_csv(path, sep=sep, header=0, usecols=positions, dtype=str, na_filter=False,
                                encoding=encoding, engine="c")
        except pd.errors.ParserError:
            pass
    if frame is not None and len(frame) == shape.records:
        # usecols returns columns in file order; restore the requested order.
        frame.columns = [shape.header[position] for position in sorted(positions)]
        return frame[selected] if selected != list(frame.columns) else frame
    return _parse_with_csv(path, shape, positions, selected, sep, encoding)


_BARE_CR = re.compile(rb"\r(?!\n)")


def _csv_records_needed(path) -> bool:
    """Whether the file has NUL bytes or a bare-CR line ending.

    pandas ends a field at NUL, and treats a blank line between bare CRs
    differently from the csv module, while producing the same number of rows.
    """
    with open(path, "rb") as handle:
        previous = b""
        while chunk := handle.read(1 << 20):
            if b"\x00" in chunk:
                return True
            # Keep the last byte of the previous chunk, so a CR at a chunk boundary sees what follows it.
            window = previous + chunk
            if b"\r" in window and _BARE_CR.search(window[:-1] if window.endswith(b"\r") else window):
                return True
            previous = window[-1:]
    return previous == b"\r"


def _parse_with_csv(path, shape, positions, selected, sep, encoding) -> pd.DataFrame:
    """The csv module's records, for the rare inputs pandas tokenises differently."""
    with open(path, encoding=encoding, newline="") as handle:
        reader = csv.reader(handle, delimiter=sep)
        next(reader)  # the header
        records = [record for record in reader if record]
    data = {name: [record[position] for record in records] for name, position in zip(selected, positions)}
    return pd.DataFrame(data, columns=selected, dtype=object)


def read_table(path, *, required: Iterable[str] = (), columns: Optional[Iterable[str]] = None,
               sep: str = "\t", encoding: str = "utf-8-sig") -> pd.DataFrame:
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


def write_table(frame: pd.DataFrame, destination, *, columns: Optional[list[str]] = None, sep: str = "\t",
                lineterminator: str = "\n", na_rep: str = "", float_format=None) -> None:
    """Write `frame` (no index) to a path or an open text handle.

    Values are quoted as the csv module quotes them (pandas writes through it).
    Float columns use `float_format` (called with each numpy float) when given,
    otherwise numpy's formatting; missing values are written as `na_rep`. Pass
    `float_format=str` to reproduce `Series.astype(str)` exactly: numpy's array
    formatting differs for subnormal values once a library has enabled
    flush-to-zero in the process (pyhmmer does).
    """
    options = dict(sep=sep, index=False, columns=columns, lineterminator=lineterminator,
                   na_rep=na_rep, float_format=float_format)
    if isinstance(destination, (str, Path)):
        with open(destination, "w", encoding="utf-8", newline="") as handle:
            frame.to_csv(handle, **options)
    else:
        frame.to_csv(destination, **options)


def raise_first_problem(checks: list[tuple[pd.Series, Callable[[object], str]]]) -> None:
    """Raise ValueError for the first row that fails any check.

    `checks` are (failing-rows mask, message builder) pairs in the order a
    row-by-row loop would apply them, so the error is the one that loop would
    have raised: the earliest failing row, and for it the first failing check.
    The message builder receives that row's index label.
    """
    first = None
    for mask, message in checks:
        failing = mask.to_numpy().nonzero()[0]
        if len(failing) and (first is None or failing[0] < first[0]):
            first = (failing[0], mask.index[failing[0]], message)
    if first is not None:
        raise ValueError(first[2](first[1]))


def parse_distinct(values: pd.Series, parse: Callable) -> tuple[dict, dict]:
    """Parse each distinct value once: ({value: result} for successes, {value: error} for failures).

    Callers report the first failing row with `raise_first_problem`, using the
    parser's own error message.
    """
    parsed = unique_values(values, parse)
    errors = {value: result for value, result in parsed.items() if isinstance(result, ValueError)}
    results = {value: result for value, result in parsed.items() if value not in errors}
    return results, errors


def unique_values(values: pd.Series, parse: Callable) -> dict:
    """{value: parse(value)} for each distinct value, in order of first appearance.

    Domain parsers then run once per distinct value. A parser error is stored
    in place of the result so that callers can report the first failing row.
    """
    parsed = {}
    for value in pd.unique(values):
        try:
            parsed[value] = parse(value)
        except ValueError as error:
            parsed[value] = error
    return parsed


def write_records(rows: list[dict], destination, columns: list[str], *, lineterminator: str = "\n",
                  sep: str = "\t") -> None:
    """Write result records from domain logic (dictionaries) to a path or open text handle.

    These are per-genome or per-hit results built in Python, not tables read
    with pandas, so they are written with csv.DictWriter as before: each value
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
