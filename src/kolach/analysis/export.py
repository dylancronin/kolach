"""Export Kolach consensus annotations to standard bioinformatics formats.

Supported formats:
- ``kegg-mapper``: two-column ``gene_id<TAB>KO`` TSV (no header) for KEGG Mapper.
- ``anvio``: five-column ``functions-txt`` TSV for ``anvi-import-functions``.
- ``fasta``: annotated protein FASTA with KO/definition/dbCAN appended to headers.
- ``gff3``: GFF3 with ``ko``, ``product``, ``consensus_level``, and ``dbcan`` attributes.
- ``genbank``: per-genome GenBank (``.gbk``) flatfiles combining contigs, GFF CDS
  coordinates, protein translations, and functional qualifiers.
"""

from __future__ import annotations

from collections import defaultdict
from datetime import datetime, timezone
import hashlib
import math
from pathlib import Path
import re
from tempfile import TemporaryDirectory
from typing import Iterable

from kolach.run.genomes import COMPRESSED_SUFFIXES, GENE_ID_SEPARATOR, genome_name
from kolach.run.layout import GENES_DIR, annotation_directory, read_path
from kolach.run.directory import RunDirectory
from kolach.utils.tables import open_text, read_table, write_records

EXPORT_FORMATS = ("gff3", "genbank", "anvio", "kegg-mapper", "fasta")

_PRODIGAL_ID = re.compile(r"\d+_(\d+)")
_KO_TOKEN = re.compile(r"K\d{5,6}")
_MISSING_TOKENS = frozenset({"", "-", "None", "nan"})
_ANVIO_COLUMNS = ["gene_callers_id", "source", "accession", "function", "e_value"]
_MONTH_ABBR = ("JAN", "FEB", "MAR", "APR", "MAY", "JUN", "JUL", "AUG", "SEP", "OCT", "NOV", "DEC")
_MODEL_TRANSL_TABLE = re.compile(r"(?:^|;)transl_table=([0-9]+)(?:;|$)")


def _is_missing(value: str | None) -> bool:
    return value is None or value.strip() in _MISSING_TOKENS


def _split_tokens(value: str | None) -> list[str]:
    if _is_missing(value):
        return []
    tokens = [tok.strip() for tok in re.split(r"[,;\s]+", value.strip()) if tok.strip()]
    return list(dict.fromkeys(tokens))


def _parse_ko_list(value: str | None) -> list[str]:
    return [tok for tok in _split_tokens(value) if _KO_TOKEN.fullmatch(tok)]


def _normalize_paths(value: Iterable[str | Path] | str | Path | None) -> list[Path]:
    if value is None:
        return []
    if isinstance(value, (str, Path)):
        return [Path(value).expanduser()]
    return [Path(item).expanduser() for item in value]


def _gff_stem(path: Path) -> str:
    if path.suffix.lower() in COMPRESSED_SUFFIXES:
        path = path.with_suffix("")
    return path.stem


def _export_path(directory: Path, filename: str) -> Path:
    if Path(filename).name != filename or filename in (".", ".."):
        raise ValueError(f"Unsafe export filename: {filename!r}")
    return directory / filename


def _publish_exports(staged, destination: Path, inputs: list[Path]) -> dict[str, list[Path]]:
    """Validate every destination before publishing any generated file."""
    protected = {path.resolve() for path in inputs}
    identities = set()
    for path in protected:
        if path.exists():
            stat = path.stat()
            identities.add((stat.st_dev, stat.st_ino))

    outputs = {}
    seen = set()
    for fmt, paths in staged.items():
        outputs[fmt] = []
        for path in paths:
            final = destination / path.name
            if final in seen:
                raise ValueError(f"Multiple exports would write to {final}")
            seen.add(final)
            if final.resolve() in protected:
                raise ValueError(f"Export output would overwrite an input file: {final}")
            if final.exists():
                stat = final.stat()
                if (stat.st_dev, stat.st_ino) in identities:
                    raise ValueError(f"Export output would overwrite an input file: {final}")
            if final.is_symlink() or (final.exists() and not final.is_file()):
                raise ValueError(f"Export output is not a regular file: {final}")
            outputs[fmt].append(final)

    for fmt, paths in staged.items():
        for path, final in zip(paths, outputs[fmt]):
            path.replace(final)
    return outputs


def _gff3_escape(value: str) -> str:
    """Percent-encode a GFF3 column-9 attribute value per GFF3 spec v1.26."""
    out: list[str] = []
    for ch in value:
        code = ord(ch)
        if ch in "%;=&,\t\n\r" or code < 0x20 or code == 0x7F:
            out.append(f"%{code:02X}")
        else:
            out.append(ch)
    return "".join(out)


def _sanitize_header_text(text: str) -> str:
    return " ".join(text.split())


def _best_evalue(row: dict[str, str]) -> str:
    """Pick the smallest finite non-negative e-value across KO tools, else '0.0'."""
    candidates: list[float] = []
    for col in ("kofam_evalue", "eggnog_evalue"):
        raw = row.get(col)
        if _is_missing(raw):
            continue
        try:
            val = float(raw.strip())
        except ValueError:
            continue
        if math.isfinite(val) and val >= 0:
            candidates.append(val)
    if not candidates:
        return "0.0"
    best = min(candidates)
    return f"{best:g}"


def _read_fasta_records(path: Path) -> list[tuple[str, str, str]]:
    """Read a FASTA file into [(seq_id, rest_of_header, sequence), ...]."""
    records: list[tuple[str, str, str]] = []
    seq_id: str | None = None
    rest = ""
    chunks: list[str] = []
    with open_text(path) as handle:
        for line in handle:
            if line.startswith(">"):
                if seq_id is not None:
                    records.append((seq_id, rest, "".join(chunks)))
                header = line[1:].rstrip("\r\n")
                parts = header.split(None, 1)
                seq_id = parts[0] if parts else ""
                rest = parts[1] if len(parts) > 1 else ""
                chunks = []
            elif seq_id is not None:
                seq = line.strip()
                if seq:
                    chunks.append(seq)
    if seq_id is not None:
        records.append((seq_id, rest, "".join(chunks)))
    return records


def _wrap_sequence(seq: str, width: int = 60) -> list[str]:
    return [seq[i:i + width] for i in range(0, len(seq), width)] if seq else []


def _resolve_annotation_table(
    annotation_dir: str | Path | None,
    annotation_table: str | Path | None,
) -> tuple[Path, Path]:
    """Return (table_path, run_dir)."""
    if annotation_table is not None:
        table_path = Path(annotation_table).expanduser().resolve()
        if not table_path.is_file():
            raise FileNotFoundError(f"Annotation table not found: {table_path}")
        run_dir = (
            Path(annotation_dir).expanduser().resolve()
            if annotation_dir is not None
            else annotation_directory(table_path)
        )
        return table_path, run_dir
    if annotation_dir is None:
        raise ValueError("Supply either annotation_dir or annotation_table")
    run_dir = Path(annotation_dir).expanduser().resolve()
    table_path = RunDirectory(run_dir).annotations
    if not table_path.is_file():
        raise FileNotFoundError(f"Annotation table not found in {run_dir}: expected {table_path}")
    return table_path, run_dir


def _run_genome_names(run_dir: Path) -> list[str]:
    """The single-genome run's names (--genome-id and the FASTA name) from its manifest."""
    try:
        manifest = RunDirectory(run_dir).manifest
    except (OSError, ValueError):
        return []
    settings = manifest.get("settings") if isinstance(manifest.get("settings"), dict) else {}
    names = [settings.get("genome_id")]
    names += [item.get("genome") for item in manifest.get("inputs") or [] if isinstance(item, dict)]
    return [str(name) for name in dict.fromkeys(names) if name]


def _load_annotations(
    table_path: Path, genomes_filter: Iterable[str] | None = None, run_genomes: Iterable[str] | None = None
) -> tuple[list[dict[str, str]], list[str], list[str], bool]:
    """Load annotation rows, selected genomes, all run genomes, and multi-genome flag."""
    frame = read_table(table_path, required=("gene_id", "accepted_ko"))
    rows = frame.to_dicts()
    has_genome_col = "genome" in frame.columns

    if has_genome_col:
        all_genomes = list(dict.fromkeys(row["genome"] for row in rows if row["genome"]))
        is_multi_run = len(all_genomes) > 1
        present_genomes = all_genomes
        if genomes_filter is not None:
            wanted = list(dict.fromkeys(genomes_filter))
            unknown = [g for g in wanted if g not in set(all_genomes)]
            if unknown:
                raise ValueError(f"Requested genome(s) not found in annotation table: {', '.join(unknown)}")
            wanted_set = set(wanted)
            rows = [row for row in rows if row["genome"] in wanted_set]
            present_genomes = wanted
        return rows, present_genomes, all_genomes, is_multi_run

    if genomes_filter is not None:
        wanted = list(dict.fromkeys(genomes_filter))
        if len(wanted) > 1:
            raise ValueError("Cannot filter multiple genomes on an annotation table without a 'genome' column")
        names = list(run_genomes or ())
        if not names:
            raise ValueError("Cannot check the requested genome: the annotation table has no 'genome' column "
                             "and the run manifest names no genome; omit --genomes")
        if wanted[0] not in names:
            raise ValueError(f"Requested genome(s) not found in this run: {wanted[0]} (the run has {', '.join(names)})")
        return rows, wanted, wanted, False
    return rows, [], [], False


class _AnnotationIndex:
    """Lookup helper mapping raw or prefixed gene IDs to annotation rows."""

    def __init__(self, rows: list[dict[str, str]]):
        self.rows = rows
        self.by_gene_id: dict[str, dict[str, str]] = {}
        self.by_genome_source: dict[tuple[str, str], dict[str, str]] = {}
        for row in rows:
            gid = row["gene_id"]
            self.by_gene_id[gid] = row
            genome = row.get("genome", "")
            if genome:
                src = row.get("source_gene_id") or ""
                if not src:
                    prefix = genome + GENE_ID_SEPARATOR
                    src = gid[len(prefix):] if gid.startswith(prefix) else gid
                self.by_genome_source[(genome, src)] = row

    def lookup(self, candidate_ids: list[str], genome: str | None = None) -> dict[str, str] | None:
        for cid in candidate_ids:
            if not cid:
                continue
            if genome:
                prefixed = f"{genome}{GENE_ID_SEPARATOR}{cid}"
                if prefixed in self.by_gene_id:
                    return self.by_gene_id[prefixed]
                if (genome, cid) in self.by_genome_source:
                    return self.by_genome_source[(genome, cid)]
            if cid in self.by_gene_id:
                return self.by_gene_id[cid]
        return None


def _cds_candidate_ids(seqid: str, source: str, attr_id: str) -> list[str]:
    ids: list[str] = []
    if attr_id:
        ids.append(attr_id)
    if attr_id and source.lower().startswith(("prodigal", "pyrodigal")):
        match = _PRODIGAL_ID.fullmatch(attr_id)
        if match:
            ids.insert(0, f"{seqid}_{match.group(1)}")
    return ids


def _discover_gene_files(
    run_dir: Path,
    *,
    explicit: list[Path],
    suffix: str,
    single_logical_name: str,
    known_genomes: list[str],
    all_genomes: list[str],
    is_multi: bool,
    kind_label: str,
) -> list[tuple[Path, str | None]]:
    """Return [(path, genome_or_None), ...] for GFF or protein FASTA files."""
    if explicit:
        for p in explicit:
            if not p.is_file():
                raise FileNotFoundError(f"{kind_label} file not found: {p}")
        known_set = set(known_genomes)
        all_set = set(all_genomes) or known_set
        result: list[tuple[Path, str | None]] = []
        for p in explicit:
            stem = _gff_stem(p) if suffix == ".gff" else genome_name(p)
            owner = stem if stem in all_set else (
                next((parent.name for parent in p.resolve().parents if parent.name in all_set), None)
            )
            if owner is None and not is_multi and len(known_genomes) == 1:
                owner = known_genomes[0]
            if is_multi:
                if owner is None:
                    raise ValueError(
                        f"Could not match {kind_label} file {p} to any genome in this multi-genome run; "
                        f"name files '<genome>{suffix}' or place them in genome-named directories."
                    )
                if known_set and owner not in known_set:
                    continue
            result.append((p, owner))
        if is_multi and known_genomes:
            found_owners = {owner for _, owner in result}
            missing = [g for g in known_genomes if g not in found_owners]
            if missing:
                raise FileNotFoundError(
                    f"Missing {kind_label} file(s) for requested genome(s): {', '.join(missing)}"
                )
        return result

    run = RunDirectory(run_dir)
    if run.manifest.get("input_type") == "protein":
        raise FileNotFoundError(f"No predicted {kind_label} for a protein-input run; supply explicit paths.")

    genes_dir = run_dir / GENES_DIR
    if is_multi and known_genomes:
        found: list[tuple[Path, str | None]] = []
        missing: list[str] = []
        for g in known_genomes:
            candidate = genes_dir / f"{g}{suffix}"
            if run.current_prediction(candidate):
                found.append((candidate, g))
            else:
                missing.append(g)
        if missing:
            raise FileNotFoundError(
                f"Missing {kind_label} file(s) under {genes_dir} for genome(s): {', '.join(missing)}; "
                f"supply explicit {kind_label.lower()} path(s)."
            )
        return found

    single = read_path(run_dir, single_logical_name)
    if run.current_prediction(single):
        owner = known_genomes[0] if len(known_genomes) == 1 else None
        return [(single, owner)]

    if genes_dir.is_dir():
        candidates = sorted(
            p for p in genes_dir.iterdir()
            if not p.name.startswith(".") and p.name.endswith(suffix) and run.current_prediction(p)
        )
        if candidates:
            if len(candidates) == 1 and not is_multi:
                owner = known_genomes[0] if len(known_genomes) == 1 else None
                return [(candidates[0], owner)]
            known_set = set(known_genomes)
            matched = [
                (p, (_gff_stem(p) if suffix == ".gff" else genome_name(p)))
                for p in candidates
            ]
            if known_set:
                matched = [(p, g) for p, g in matched if g in known_set]
            if matched:
                return matched

    raise FileNotFoundError(
        f"Could not find {kind_label} file(s) under {genes_dir}; supply explicit {kind_label.lower()} path(s)."
    )


def _export_kegg_mapper(
    rows: list[dict[str, str]],
    output_dir: Path,
    *,
    include_alternatives: bool = False,
) -> list[Path]:
    out_path = output_dir / "kolach_kegg_mapper.tsv"
    lines: list[str] = []
    for row in rows:
        gid = row["gene_id"]
        kos: list[str] = []
        for ko in _parse_ko_list(row.get("accepted_ko")):
            if ko not in kos:
                kos.append(ko)
        if include_alternatives:
            for ko in _parse_ko_list(row.get("alternative_kos")):
                if ko not in kos:
                    kos.append(ko)
        for ko in kos:
            lines.append(f"{gid}\t{ko}\n")
    out_path.write_text("".join(lines), encoding="utf-8")
    return [out_path]


def _export_anvio(
    rows: list[dict[str, str]],
    output_dir: Path,
    *,
    include_alternatives: bool = False,
    gene_map: Path | None = None,
) -> list[Path]:
    out_path = output_dir / "kolach_anvio_functions.tsv"
    records: list[dict[str, str]] = []
    for row in rows:
        gid = row["gene_id"]
        definition = "" if _is_missing(row.get("definition")) else _sanitize_header_text(row["definition"])
        e_value = _best_evalue(row)

        accepted_kos = _parse_ko_list(row.get("accepted_ko"))
        for ko in accepted_kos:
            records.append({
                "gene_callers_id": gid,
                "source": "kolach_KO",
                "accession": ko,
                "function": definition or ko,
                "e_value": e_value,
            })

        if include_alternatives:
            alt_def = "" if _is_missing(row.get("alternative_definition")) else _sanitize_header_text(row["alternative_definition"])
            for ko in _parse_ko_list(row.get("alternative_kos")):
                if ko in accepted_kos:
                    continue
                records.append({
                    "gene_callers_id": gid,
                    "source": "kolach_KO_alternative",
                    "accession": ko,
                    "function": alt_def or ko,
                    "e_value": "0.0",
                })

        dbcan_fams = _split_tokens(row.get("dbcan_id"))
        if dbcan_fams:
            substrate = "" if _is_missing(row.get("dbcan_sub_substrate")) else _sanitize_header_text(row["dbcan_sub_substrate"])
            for fam in dbcan_fams:
                func = f"{fam} ({substrate})" if substrate else fam
                records.append({
                    "gene_callers_id": gid,
                    "source": "kolach_dbCAN",
                    "accession": fam,
                    "function": func,
                    "e_value": "0.0",
                })

    mapping = {}
    if gene_map is not None:
        table = read_table(gene_map, required=("gene_id", "gene_callers_id"))
        for gene, target in table.select("gene_id", "gene_callers_id").iter_rows():
            if not gene or gene in mapping:
                raise ValueError(f"Missing or duplicate gene_id {gene!r} in anvi'o gene map {gene_map}")
            mapping[gene] = target

    used_ids = {}
    exported_ids = {}
    for gene in dict.fromkeys(record["gene_callers_id"] for record in records):
        target = gene if gene_map is None else mapping.get(gene)
        if target is None or not re.fullmatch(r"[0-9]+", target):
            raise ValueError(
                f"Gene {gene!r} needs an integer gene_callers_id in the target anvi'o database. "
                "Supply --anvio-gene-map with gene_id and gene_callers_id columns."
            )
        number = int(target)
        if number in used_ids:
            raise ValueError(f"Genes {used_ids[number]!r} and {gene!r} share anvi'o gene_callers_id {number}")
        used_ids[number] = gene
        exported_ids[gene] = target
    for record in records:
        record["gene_callers_id"] = exported_ids[record["gene_callers_id"]]
    write_records(records, out_path, _ANVIO_COLUMNS)
    return [out_path]


def _export_fasta(
    index: _AnnotationIndex,
    output_dir: Path,
    *,
    sources: list[tuple[Path, str | None]],
    is_multi: bool,
) -> list[Path]:
    written: list[Path] = []
    use_per_genome_names = len(sources) > 1 or (is_multi and all(owner for _, owner in sources))
    for path, owner in sources:
        out_name = f"{owner or genome_name(path)}.faa" if use_per_genome_names else "kolach_proteins.faa"
        out_path = _export_path(output_dir, out_name)
        with open(out_path, "w", encoding="utf-8", newline="\n") as out:
            for seq_id, rest, seq in _read_fasta_records(path):
                row = index.lookup([seq_id], genome=owner)
                extras: list[str] = []
                if row is not None:
                    ko = row.get("accepted_ko", "").strip()
                    if not _is_missing(ko):
                        extras.append(f"[KO={ko}]")
                    defn = row.get("definition", "").strip()
                    if not _is_missing(defn):
                        extras.append(_sanitize_header_text(defn))
                    dbcan = row.get("dbcan_id", "").strip()
                    if not _is_missing(dbcan):
                        extras.append(f"[dbCAN={dbcan}]")
                header_parts = [seq_id]
                if rest:
                    header_parts.append(rest)
                if extras:
                    header_parts.append(" ".join(extras))
                out.write(f">{' '.join(header_parts)}\n")
                for line in _wrap_sequence(seq, 60):
                    out.write(f"{line}\n")
        written.append(out_path)
    return written


def _parse_gff_attributes(raw: str) -> list[tuple[str, str]]:
    if raw.strip() in ("", "."):
        return []
    pairs: list[tuple[str, str]] = []
    for item in raw.split(";"):
        item = item.strip()
        if not item:
            continue
        if "=" in item:
            key, val = item.split("=", 1)
            pairs.append((key.strip(), val.strip()))
    return pairs


def _format_gff_attributes(pairs: list[tuple[str, str]]) -> str:
    if not pairs:
        return "."
    return ";".join(f"{k}={v}" for k, v in pairs)


def _export_gff3(
    index: _AnnotationIndex,
    output_dir: Path,
    *,
    sources: list[tuple[Path, str | None]],
    is_multi: bool,
) -> list[Path]:
    written: list[Path] = []
    use_per_genome_names = len(sources) > 1 or (is_multi and all(owner for _, owner in sources))
    managed_keys = {"ko", "product", "consensus_level", "dbcan"}

    for path, owner in sources:
        out_name = f"{owner or _gff_stem(path)}.gff3" if use_per_genome_names else "kolach_annotations.gff3"
        out_path = _export_path(output_dir, out_name)
        with open_text(path) as handle, open(out_path, "w", encoding="utf-8", newline="\n") as out:
            in_fasta = False
            saw_version = False
            first_line = True
            for raw_line in handle:
                line = raw_line.rstrip("\r\n")
                if first_line:
                    first_line = False
                    if line.startswith("##gff-version"):
                        saw_version = True
                        out.write(line + "\n")
                        continue
                    out.write("##gff-version 3\n")
                    saw_version = True
                if in_fasta:
                    out.write(line + "\n")
                    continue
                if line.startswith("##FASTA"):
                    in_fasta = True
                    out.write(line + "\n")
                    continue
                if not line or line.startswith("#"):
                    out.write(line + "\n")
                    continue
                cells = line.split("\t")
                if len(cells) < 9:
                    out.write(line + "\n")
                    continue
                if cells[2] == "CDS":
                    pairs = _parse_gff_attributes(cells[8])
                    attr_map = dict(pairs)
                    candidates = _cds_candidate_ids(cells[0], cells[1], attr_map.get("ID", ""))
                    row = index.lookup(candidates, genome=owner)
                    if row is not None:
                        kept = [(k, v) for k, v in pairs if k not in managed_keys]
                        ko = row.get("accepted_ko", "").strip()
                        if not _is_missing(ko):
                            kept.append(("ko", _gff3_escape(ko)))
                        defn = row.get("definition", "").strip()
                        if not _is_missing(defn):
                            kept.append(("product", _gff3_escape(_sanitize_header_text(defn))))
                        consensus = row.get("consensus_level", "").strip()
                        if not _is_missing(consensus):
                            kept.append(("consensus_level", _gff3_escape(consensus)))
                        dbcan_fams = _split_tokens(row.get("dbcan_id"))
                        if dbcan_fams:
                            kept.append(("dbcan", ",".join(_gff3_escape(f) for f in dbcan_fams)))
                        cells[8] = _format_gff_attributes(kept)
                out.write("\t".join(cells[:9]) + "\n")
            if not saw_version:
                out.write("##gff-version 3\n")
        written.append(out_path)
    return written


def _format_gbk_qualifier(key: str, value: str, *, quoted: bool = True, hard_wrap: bool = False) -> list[str]:
    """Format a GenBank feature qualifier wrapped to <= 79 chars with 21-space indent."""
    indent = " " * 21
    max_width = 79 - len(indent)  # 58 chars
    clean_value = "".join(value.split()) if hard_wrap else _sanitize_header_text(value)
    if quoted:
        escaped = clean_value.replace('"', '""')
        full = f'/{key}="{escaped}"'
    else:
        full = f"/{key}={clean_value}"
    if len(full) <= max_width:
        return [indent + full]

    lines: list[str] = []
    if hard_wrap:
        for i in range(0, len(full), max_width):
            lines.append(indent + full[i:i + max_width])
        return lines

    # Word-wrap text qualifiers, falling back to hard-wrap for long tokens.
    remaining = full
    while len(remaining) > max_width:
        split_at = remaining.rfind(" ", 0, max_width + 1)
        if split_at <= 0:
            split_at = max_width
            lines.append(indent + remaining[:split_at])
            remaining = remaining[split_at:]
        else:
            lines.append(indent + remaining[:split_at])
            remaining = remaining[split_at + 1:]
    if remaining:
        lines.append(indent + remaining)
    return lines


def _locus_name(contig_id: str) -> str:
    """A LOCUS name that fits GenBank's 16-character field; ACCESSION/VERSION keep the full ID."""
    name = re.sub(r"\s+", "_", contig_id) or "contig"
    if len(name) <= 16:
        return name
    return f"{name[:7]}_{hashlib.sha1(name.encode('utf-8')).hexdigest()[:8]}"


def _format_gbk_origin(sequence: str) -> list[str]:
    """Format nucleotide sequence in standard GenBank ORIGIN 60-bp blocks."""
    seq = sequence.lower()
    lines = ["ORIGIN"]
    for offset in range(0, len(seq), 60):
        chunk = seq[offset:offset + 60]
        groups = " ".join(chunk[j:j + 10] for j in range(0, len(chunk), 10))
        lines.append(f"{offset + 1:>9} {groups}")
    lines.append("//")
    return lines


def _read_gff_cds_by_contig(path: Path) -> dict[str, list[dict]]:
    """Parse CDS features from a GFF3 file grouped by contig."""
    by_contig: dict[str, list[dict]] = defaultdict(list)
    model_table = "11"
    with open_text(path) as handle:
        for raw_line in handle:
            if raw_line.startswith("##FASTA"):
                break
            if raw_line.startswith("# Sequence Data:"):
                model_table = "11"
            elif raw_line.startswith("# Model Data:"):
                match = _MODEL_TRANSL_TABLE.search(raw_line.rstrip())
                if match:
                    model_table = match.group(1)
            if raw_line.startswith("#") or not raw_line.strip():
                continue
            cells = raw_line.rstrip("\r\n").split("\t")
            if len(cells) < 9 or cells[2] != "CDS":
                continue
            if not (cells[3].isdigit() and cells[4].isdigit()):
                continue
            start, end = int(cells[3]), int(cells[4])
            if start > end:
                start, end = end, start
            strand = "-" if cells[6].strip() == "-" else "+"
            phase_raw = cells[7].strip()
            phase = int(phase_raw) if phase_raw in {"0", "1", "2"} else 0
            attr_map = dict(_parse_gff_attributes(cells[8]))
            default_table = model_table if cells[1].lower().startswith(("prodigal", "pyrodigal")) else "11"
            transl_table = attr_map.get("transl_table", default_table)
            if not re.fullmatch(r"[1-9][0-9]*", transl_table):
                raise ValueError(f"Invalid transl_table {transl_table!r} for contig {cells[0]!r} in {path}")
            attr_id = attr_map.get("ID", "")
            candidates = _cds_candidate_ids(cells[0], cells[1], attr_id)
            by_contig[cells[0]].append({
                "start": start,
                "end": end,
                "strand": strand,
                "phase": phase,
                "transl_table": transl_table,
                "candidates": candidates,
                "locus_tag": candidates[0] if candidates else f"{cells[0]}_{start}_{end}",
            })
    for features in by_contig.values():
        features.sort(key=lambda item: (item["start"], item["end"]))
    return by_contig


def _export_genbank(
    index: _AnnotationIndex,
    output_dir: Path,
    *,
    gff_sources: list[tuple[Path, str | None]],
    contigs: list[Path],
    protein_sources: list[tuple[Path, str | None]],
    known_genomes: list[str],
    all_genomes: list[str],
    is_multi: bool,
) -> list[Path]:
    if not contigs:
        raise ValueError("GenBank export requires contig FASTA file(s) via contigs / --contigs")
    for p in contigs:
        if not p.is_file():
            raise FileNotFoundError(f"Contig FASTA file not found: {p}")

    # Build per-genome protein lookup: (owner, seq_id) -> sequence, plus fallback seq_id -> sequence (single-genome only).
    proteins_by_owner: dict[tuple[str | None, str], str] = {}
    proteins_any: dict[str, str] = {}
    for p_path, p_owner in protein_sources:
        for seq_id, _, seq in _read_fasta_records(p_path):
            clean = seq.rstrip("*")
            proteins_by_owner[(p_owner, seq_id)] = clean
            proteins_any.setdefault(seq_id, clean)

    # Map contig files to genomes.
    known_set = set(known_genomes)
    all_set = set(all_genomes) or known_set
    contigs_by_owner: dict[str | None, list[Path]] = defaultdict(list)
    for c_path in contigs:
        stem = genome_name(c_path)
        owner = stem if stem in all_set else (
            next((parent.name for parent in c_path.resolve().parents if parent.name in all_set), None)
        )
        if owner is None and not is_multi and len(gff_sources) == 1:
            owner = gff_sources[0][1]
        if is_multi:
            if owner is None:
                raise ValueError(
                    f"Could not match contig FASTA {c_path} to any genome in this multi-genome run; "
                    "name contig files '<genome>.fna' or place them in genome-named directories."
                )
            if known_set and owner not in known_set:
                continue
        contigs_by_owner[owner].append(c_path)

    now = datetime.now(timezone.utc)
    date_str = f"{now.day:02d}-{_MONTH_ABBR[now.month - 1]}-{now.year}"

    written: list[Path] = []
    use_per_genome_names = len(gff_sources) > 1 or (is_multi and all(owner for _, owner in gff_sources))

    for gff_path, owner in gff_sources:
        contig_files = contigs_by_owner.get(owner) or (contigs if len(gff_sources) == 1 else [])
        if not contig_files:
            raise FileNotFoundError(
                f"No contig FASTA matched genome {owner!r}; name contig files '<genome>.fna' "
                "or place them in genome-named directories."
            )
        cds_by_contig = _read_gff_cds_by_contig(gff_path)
        records_by_file = [_read_fasta_records(path) for path in contig_files]
        contig_ids = [name for records in records_by_file for name, _, _ in records]
        if not contig_ids or len(set(contig_ids)) != len(contig_ids):
            raise ValueError(f"Contig FASTA files for {gff_path} are empty or contain duplicate contig IDs")
        absent = cds_by_contig.keys() - set(contig_ids)
        if absent:
            raise ValueError(f"CDS contigs in {gff_path} are missing from the contig FASTA: {', '.join(sorted(absent))}")
        genome_label = owner or genome_name(contig_files[0])
        out_name = f"{genome_label}.gbk" if use_per_genome_names else "kolach_annotations.gbk"
        out_path = _export_path(output_dir, out_name)

        with open(out_path, "w", encoding="utf-8", newline="\n") as out:
            for records in records_by_file:
                for contig_id, _, seq in records:
                    seq_len = len(seq)
                    locus_name = _locus_name(contig_id)
                    out.write(
                        f"LOCUS       {locus_name:<16} {seq_len:>11} bp    DNA     linear   BCT {date_str}\n"
                    )
                    out.write(f"DEFINITION  {genome_label} {contig_id}.\n")
                    out.write(f"ACCESSION   {contig_id}\n")
                    out.write(f"VERSION     {contig_id}\n")
                    out.write("KEYWORDS    .\n")
                    out.write(f"SOURCE      {genome_label}\n")
                    out.write(f"  ORGANISM  {genome_label}\n")
                    out.write("            Unclassified.\n")
                    out.write("FEATURES             Location/Qualifiers\n")
                    if seq_len > 0:
                        out.write(f"     source          1..{seq_len}\n")
                        for line in _format_gbk_qualifier("organism", genome_label):
                            out.write(line + "\n")
                        for line in _format_gbk_qualifier("mol_type", "genomic DNA"):
                            out.write(line + "\n")

                    for cds in cds_by_contig.get(contig_id, []):
                        start, end = cds["start"], cds["end"]
                        if seq_len == 0 or start < 1 or end > seq_len:
                            raise ValueError(
                                f"CDS {cds['locus_tag']!r} ({start}..{end}) is out of bounds for "
                                f"contig {contig_id!r} (length {seq_len} bp); verify GFF and contig FASTA match."
                            )
                        location = f"complement({start}..{end})" if cds["strand"] == "-" else f"{start}..{end}"
                        out.write(f"     {'CDS':<16}{location}\n")

                        row = index.lookup(cds["candidates"], genome=owner)
                        locus_tag = row["gene_id"] if row is not None else cds["locus_tag"]
                        for line in _format_gbk_qualifier("locus_tag", locus_tag):
                            out.write(line + "\n")
                        for line in _format_gbk_qualifier("codon_start", str(cds["phase"] + 1), quoted=False):
                            out.write(line + "\n")
                        for line in _format_gbk_qualifier("transl_table", cds["transl_table"], quoted=False):
                            out.write(line + "\n")

                        product = "hypothetical protein"
                        if row is not None and not _is_missing(row.get("definition")):
                            product = _sanitize_header_text(row["definition"])
                        for line in _format_gbk_qualifier("product", product):
                            out.write(line + "\n")

                        if row is not None:
                            for ko in _parse_ko_list(row.get("accepted_ko")):
                                for line in _format_gbk_qualifier("db_xref", f"KEGG:{ko}"):
                                    out.write(line + "\n")
                            for fam in _split_tokens(row.get("dbcan_id")):
                                for line in _format_gbk_qualifier("db_xref", f"CAZy:{fam}"):
                                    out.write(line + "\n")
                            consensus = row.get("consensus_level", "").strip()
                            if not _is_missing(consensus):
                                for line in _format_gbk_qualifier("note", f"kolach_consensus:{consensus}"):
                                    out.write(line + "\n")

                        translation = None
                        for cid in cds["candidates"]:
                            translation = (
                                proteins_by_owner.get((owner, cid))
                                if owner is not None
                                else (proteins_by_owner.get((None, cid)) or proteins_any.get(cid))
                            )
                            if translation:
                                break
                        if translation is None and row is not None:
                            translation = (
                                proteins_by_owner.get((owner, row["gene_id"]))
                                if owner is not None
                                else (proteins_by_owner.get((None, row["gene_id"])) or proteins_any.get(row["gene_id"]))
                            )
                        if translation:
                            for line in _format_gbk_qualifier("translation", translation, hard_wrap=True):
                                out.write(line + "\n")

                    for line in _format_gbk_origin(seq):
                        out.write(line + "\n")
        written.append(out_path)
    return written


def export_annotations(
    output_dir: str | Path,
    *,
    annotation_dir: str | Path | None = None,
    annotation_table: str | Path | None = None,
    formats: Iterable[str] = ("kegg-mapper",),
    include_alternatives: bool = False,
    gff: Iterable[str | Path] | str | Path | None = None,
    protein_fasta: Iterable[str | Path] | str | Path | None = None,
    contigs: Iterable[str | Path] | str | Path | None = None,
    genomes: Iterable[str] | None = None,
    anvio_gene_map: str | Path | None = None,
) -> dict[str, list[Path]]:
    """Export Kolach annotations to one or more bioinformatics formats.

    Parameters
    ----------
    output_dir:
        Destination directory (created if missing).
    annotation_dir:
        Completed ``kolach annotate`` output directory.
    annotation_table:
        Explicit path to ``kolach_annotations.tsv`` (overrides ``annotation_dir``'s table).
    formats:
        One or more of ``"gff3"``, ``"genbank"``, ``"anvio"``, ``"kegg-mapper"``, ``"fasta"``.
    include_alternatives:
        Include ``alternative_kos`` in ``kegg-mapper`` and ``anvio`` exports (default ``False``).
    gff:
        Explicit GFF3 file(s) for ``gff3`` / ``genbank`` export (auto-discovered otherwise).
    protein_fasta:
        Explicit protein FASTA file(s) for ``fasta`` / ``genbank`` export (auto-discovered otherwise).
    contigs:
        Contig nucleotide FASTA file(s) (required for ``genbank`` export).
    genomes:
        Optional subset of genomes to export (for multi-genome runs).
    anvio_gene_map:
        Optional TSV mapping Kolach gene_id to integer gene_callers_id in the target anvi'o database.

    Returns
    -------
    dict[str, list[Path]]
        Mapping from each requested format name to the list of written file paths.
    """
    selected = list(dict.fromkeys(formats))
    if not selected:
        raise ValueError(f"Select at least one export format from: {', '.join(EXPORT_FORMATS)}")
    invalid = [fmt for fmt in selected if fmt not in EXPORT_FORMATS]
    if invalid:
        raise ValueError(
            f"Unsupported export format(s): {', '.join(invalid)}. "
            f"Valid formats: {', '.join(EXPORT_FORMATS)}"
        )
    if anvio_gene_map is not None and "anvio" not in selected:
        raise ValueError("An anvi'o gene map requires the anvio export format")

    table_path, run_dir = _resolve_annotation_table(annotation_dir, annotation_table)
    rows, known_genomes, all_genomes, is_multi = _load_annotations(
        table_path, genomes_filter=genomes,
        run_genomes=_run_genome_names(run_dir) if genomes is not None else None,
    )
    index = _AnnotationIndex(rows)

    out_dir = Path(output_dir).expanduser().resolve()
    out_dir.mkdir(parents=True, exist_ok=True)

    gff_paths = _normalize_paths(gff)
    fasta_paths = _normalize_paths(protein_fasta)
    contig_paths = _normalize_paths(contigs)
    gene_map = Path(anvio_gene_map).expanduser() if anvio_gene_map is not None else None

    gff_sources = []
    if "gff3" in selected or "genbank" in selected:
        gff_sources = _discover_gene_files(
            run_dir, explicit=gff_paths, suffix=".gff", single_logical_name="prodigal_genes.gff",
            known_genomes=known_genomes, all_genomes=all_genomes, is_multi=is_multi, kind_label="GFF",
        )
    protein_sources = []
    if "fasta" in selected or "genbank" in selected:
        try:
            protein_sources = _discover_gene_files(
                run_dir, explicit=fasta_paths, suffix=".faa", single_logical_name="prodigal_proteins.faa",
                known_genomes=known_genomes, all_genomes=all_genomes, is_multi=is_multi, kind_label="Protein FASTA",
            )
        except FileNotFoundError:
            # GenBank can omit translations when no protein file was requested.
            if "fasta" in selected or fasta_paths:
                raise

    inputs = [table_path, *gff_paths, *fasta_paths, *contig_paths,
              *(path for path, _ in gff_sources + protein_sources)]
    if gene_map is not None:
        inputs.append(gene_map)
    with TemporaryDirectory(prefix=".kolach-export-", dir=out_dir) as temp:
        staging = Path(temp)
        written: dict[str, list[Path]] = {}
        for fmt in selected:
            if fmt == "kegg-mapper":
                written[fmt] = _export_kegg_mapper(rows, staging, include_alternatives=include_alternatives)
            elif fmt == "anvio":
                written[fmt] = _export_anvio(rows, staging, include_alternatives=include_alternatives, gene_map=gene_map)
            elif fmt == "fasta":
                written[fmt] = _export_fasta(index, staging, sources=protein_sources, is_multi=is_multi)
            elif fmt == "gff3":
                written[fmt] = _export_gff3(index, staging, sources=gff_sources, is_multi=is_multi)
            elif fmt == "genbank":
                written[fmt] = _export_genbank(
                    index, staging, gff_sources=gff_sources, contigs=contig_paths, protein_sources=protein_sources,
                    known_genomes=known_genomes, all_genomes=all_genomes, is_multi=is_multi,
                )
        return _publish_exports(written, out_dir, inputs)
