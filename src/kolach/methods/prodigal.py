"""Parallel prokaryotic gene prediction via pyrodigal."""
from concurrent.futures import ThreadPoolExecutor
import io
from pathlib import Path
import re
import shutil
import tempfile
from typing import Optional

# A fresh GeneFinder per contig numbers every contig as sequence 1; these restore
# Prodigal's run-wide <seqnum>_<n> IDs (seqnum = the contig's 1-based position).
_HEADER_ID = re.compile(r"(?m)^(>[^\n]*?# ID=)1_(?=\d+;)")
_GFF_SEQNUM = re.compile(r"(?m)^(# Sequence Data: seqnum=)1;")

PRODIGAL_MODES = ("meta", "single")
# Genetic codes supported by Prodigal / pyrodigal (matches pyrodigal.TRANSLATION_TABLES).
PRODIGAL_TRANSLATION_TABLES = frozenset({
    1, 2, 3, 4, 5, 6, 9, 10, 11, 12, 13, 14, 15, 16, 21, 22, 23, 24, 25, 26, 29, 30, 32, 33,
})
META_TRANSLATION_TABLES = frozenset({4, 11})


def validate_gene_prediction_options(
    mode: str = "meta",
    translation_table: Optional[int | str] = None,
) -> tuple[str, Optional[int | str]]:
    """Validate and normalize (mode, translation_table) for pyrodigal."""
    normalized_mode = str(mode).strip().lower()
    if normalized_mode not in PRODIGAL_MODES:
        raise ValueError(f"Unsupported prodigal mode {mode!r}; expected one of {', '.join(PRODIGAL_MODES)}.")

    if translation_table is None or str(translation_table).strip() in ("", "None"):
        normalized_table: Optional[int | str] = None
    elif isinstance(translation_table, str) and translation_table.strip().lower() == "auto":
        normalized_table = "auto"
    else:
        try:
            code = int(translation_table)
        except (TypeError, ValueError) as exc:
            raise ValueError(
                f"Invalid translation table {translation_table!r}; expected 'auto' or a valid Prodigal genetic code "
                f"({', '.join(str(t) for t in sorted(PRODIGAL_TRANSLATION_TABLES))})."
            ) from exc
        if code not in PRODIGAL_TRANSLATION_TABLES:
            raise ValueError(
                f"Unsupported translation table {code}; valid Prodigal genetic codes are: "
                f"{', '.join(str(t) for t in sorted(PRODIGAL_TRANSLATION_TABLES))}."
            )
        normalized_table = code

    if normalized_mode == "meta" and isinstance(normalized_table, int) and normalized_table not in META_TRANSLATION_TABLES:
        raise ValueError(
            f"Translation table {normalized_table} is not available in 'meta' mode "
            f"(metagenomic models only cover tables {', '.join(str(t) for t in sorted(META_TRANSLATION_TABLES))}); "
            "use --prodigal-mode single."
        )
    if normalized_mode == "single" and normalized_table == "auto":
        raise ValueError(
            "Translation table 'auto' is only supported in 'meta' mode; "
            "specify a numeric genetic code (e.g. 11, 4, 25) or omit --translation-table for --prodigal-mode single."
        )
    return normalized_mode, normalized_table


def _write_numbered(handle, write, seqnum: int, **options) -> None:
    """Write one contig's records with Prodigal's run-wide sequence number."""
    buffer = io.StringIO()
    write(buffer, **options)
    text = _HEADER_ID.sub(lambda m: f"{m.group(1)}{seqnum}_", buffer.getvalue())
    handle.write(_GFF_SEQNUM.sub(lambda m: f"{m.group(1)}{seqnum};", text))


def check_dependencies():
    """Fail fast when pyrodigal is unavailable."""
    try:
        import pyrodigal  # noqa: F401
    except ImportError as exc:
        raise ImportError(
            "Gene prediction from nucleotide genomes needs pyrodigal. "
            "Install it with `pip install pyrodigal` or activate the kolach environment."
        ) from exc


def _read_fasta(fasta_path: Path) -> list[tuple[str, str]]:
    """Read nucleotide contigs as (contig_id, sequence) pairs, rejecting empty or duplicate contigs."""
    contigs: list[tuple[str, str]] = []
    seen: set[str] = set()
    current_id: Optional[str] = None
    chunks: list[str] = []

    def _finish_contig() -> None:
        if current_id is None:
            return
        seq = "".join(chunks)
        if not seq:
            raise ValueError(f"Genome FASTA '{fasta_path}' contains an empty sequence for '{current_id}'.")
        contigs.append((current_id, seq))

    from kolach.utils.tables import open_text

    with open_text(fasta_path) as handle:
        for line in handle:
            stripped = line.strip()
            if not stripped:
                continue
            if stripped.startswith(">"):
                _finish_contig()
                header_tokens = stripped[1:].split()
                if not header_tokens:
                    raise ValueError(f"Genome FASTA '{fasta_path}' contains an empty sequence header.")
                contig_id = header_tokens[0]
                if contig_id in seen:
                    raise ValueError(f"Genome FASTA '{fasta_path}' contains duplicate contig ID '{contig_id}'.")
                seen.add(contig_id)
                current_id = contig_id
                chunks = []
            else:
                if current_id is None:
                    raise ValueError(f"Genome FASTA '{fasta_path}' has sequence data before its first header.")
                chunks.append(stripped)
        _finish_contig()

    return contigs


def predict_genes(
    genome_fasta,
    protein_fasta,
    gff_output=None,
    fna_output=None,
    threads=1,
    chunksize=None,
    mode="meta",
    translation_table=None,
    closed_ends=False,
):
    """Run pyrodigal to predict proteins from a genome FASTA.

    Args:
        genome_fasta: Path to input nucleotide FASTA (plain or .gz).
        protein_fasta: Path for predicted protein FASTA (without terminal '*' stops).
        gff_output: Optional path for GFF3 gene coordinates.
        fna_output: Optional path for predicted gene nucleotide FASTA.
        threads: Number of parallel worker threads across contigs.
        chunksize: Deprecated/unused (accepted for backwards compatibility with pprodigal callers).
        mode: Gene prediction procedure: 'meta' (default) or 'single'.
        translation_table: Optional genetic code ('auto', valid Prodigal int, or None for mode default).
        closed_ends: If True, do not allow genes to run off contig edges (default False).
    """
    del chunksize
    normalized_mode, normalized_table = validate_gene_prediction_options(mode, translation_table)
    closed = bool(closed_ends)

    check_dependencies()
    import pyrodigal

    genome_path = Path(genome_fasta).expanduser().resolve()
    if not genome_path.is_file():
        raise FileNotFoundError(f"Genome FASTA not found: '{genome_fasta}'")

    protein_path = Path(protein_fasta).expanduser().resolve()
    protein_path.parent.mkdir(parents=True, exist_ok=True)

    gff_path = None
    if gff_output is not None:
        gff_path = Path(gff_output).expanduser().resolve()
        gff_path.parent.mkdir(parents=True, exist_ok=True)

    fna_path = None
    if fna_output is not None:
        fna_path = Path(fna_output).expanduser().resolve()
        fna_path.parent.mkdir(parents=True, exist_ok=True)

    contigs = _read_fasta(genome_path)
    if not contigs:
        raise ValueError(f"Genome FASTA '{genome_fasta}' contains no sequences.")

    workers = max(1, int(threads))

    if normalized_mode == "meta":
        meta_bins = None
        if isinstance(normalized_table, int):
            meta_bins = pyrodigal.MetagenomicBins(
                b for b in pyrodigal.METAGENOMIC_BINS
                if b.training_info.translation_table == normalized_table
            )

        def _find_contig_genes(sequence: str):
            # A per-contig GeneFinder keeps predictions independent of thread count;
            # _write_numbered restores run-wide seqnum/ID numbering.
            return pyrodigal.GeneFinder(
                meta=True,
                metagenomic_bins=meta_bins,
                closed=closed,
            ).find_genes(sequence)
    else:
        single_table = 11 if normalized_table is None else int(normalized_table)
        trainer = pyrodigal.GeneFinder(meta=False, closed=closed)
        try:
            training_info = trainer.train(
                *(seq for _, seq in contigs),
                translation_table=single_table,
            )
        except ValueError as exc:
            raise ValueError(
                f"pyrodigal single-mode training failed for '{genome_fasta}' "
                f"(table {single_table}): {exc}"
            ) from exc

        def _find_contig_genes(sequence: str):
            # Reuse the single trained model across per-contig GeneFinder instances
            # so predictions remain thread-safe and independent of thread count.
            return pyrodigal.GeneFinder(
                training_info,
                meta=False,
                closed=closed,
            ).find_genes(sequence)

    if workers == 1 or len(contigs) == 1:
        predictions = [_find_contig_genes(seq) for _, seq in contigs]
    else:
        with ThreadPoolExecutor(max_workers=min(workers, len(contigs))) as executor:
            predictions = list(executor.map(_find_contig_genes, (seq for _, seq in contigs)))

    with tempfile.TemporaryDirectory(prefix="kolach_pyrodigal_") as tmpdir:
        tmp = Path(tmpdir)
        raw_proteins = tmp / "proteins.faa"
        raw_gff = tmp / "genes.gff"
        raw_fna = tmp / "genes.fna"

        total_genes = 0
        with open(raw_proteins, "w", encoding="utf-8") as faa_handle:
            for seqnum, ((contig_id, _), genes) in enumerate(zip(contigs, predictions), start=1):
                total_genes += len(genes)
                # include_stop=False omits trailing '*', which DeepKOALA maps to <unk>.
                _write_numbered(faa_handle, genes.write_translations, seqnum,
                                sequence_id=contig_id, include_stop=False)

        if total_genes == 0 or raw_proteins.stat().st_size == 0:
            raise ValueError(f"pyrodigal predicted no proteins from '{genome_fasta}'.")

        if gff_path is not None:
            with open(raw_gff, "w", encoding="utf-8") as gff_handle:
                for seqnum, ((contig_id, _), genes) in enumerate(zip(contigs, predictions), start=1):
                    _write_numbered(gff_handle, genes.write_gff, seqnum,
                                    sequence_id=contig_id, header=(seqnum == 1))

        if fna_path is not None:
            with open(raw_fna, "w", encoding="utf-8") as fna_handle:
                for seqnum, ((contig_id, _), genes) in enumerate(zip(contigs, predictions), start=1):
                    _write_numbered(fna_handle, genes.write_genes, seqnum, sequence_id=contig_id)

        shutil.copyfile(raw_proteins, protein_path)
        if gff_path is not None:
            shutil.copyfile(raw_gff, gff_path)
        if fna_path is not None:
            shutil.copyfile(raw_fna, fna_path)

    return protein_path
