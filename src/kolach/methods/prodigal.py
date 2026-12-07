"""Parallel prokaryotic gene prediction via pyrodigal (metagenomic mode)."""
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
import shutil
import tempfile
from typing import Optional

from kolach.utils.tables import open_text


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


def predict_genes(genome_fasta, protein_fasta, gff_output=None, fna_output=None, threads=1, chunksize=None):
    """Run pyrodigal in metagenomic mode (meta=True) to predict proteins from a genome FASTA.

    Args:
        genome_fasta: Path to input nucleotide FASTA (plain or .gz).
        protein_fasta: Path for predicted protein FASTA (without terminal '*' stops).
        gff_output: Optional path for GFF3 gene coordinates.
        fna_output: Optional path for predicted gene nucleotide FASTA.
        threads: Number of parallel worker threads across contigs.
        chunksize: Deprecated/unused (accepted for backwards compatibility with pprodigal callers).
    """
    del chunksize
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

    def _find_contig_genes(sequence: str):
        # A per-contig GeneFinder keeps seqnum/ID headers deterministic across thread counts.
        return pyrodigal.GeneFinder(meta=True).find_genes(sequence)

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
            for (contig_id, _), genes in zip(contigs, predictions):
                total_genes += len(genes)
                # include_stop=False omits trailing '*', which DeepKOALA maps to <unk>.
                genes.write_translations(faa_handle, sequence_id=contig_id, include_stop=False)

        if total_genes == 0 or raw_proteins.stat().st_size == 0:
            raise ValueError(f"pyrodigal predicted no proteins from '{genome_fasta}'.")

        if gff_path is not None:
            with open(raw_gff, "w", encoding="utf-8") as gff_handle:
                for index, ((contig_id, _), genes) in enumerate(zip(contigs, predictions)):
                    genes.write_gff(gff_handle, sequence_id=contig_id, header=(index == 0))

        if fna_path is not None:
            with open(raw_fna, "w", encoding="utf-8") as fna_handle:
                for (contig_id, _), genes in zip(contigs, predictions):
                    genes.write_genes(fna_handle, sequence_id=contig_id)

        shutil.copyfile(raw_proteins, protein_path)
        if gff_path is not None:
            shutil.copyfile(raw_gff, gff_path)
        if fna_path is not None:
            shutil.copyfile(raw_fna, fna_path)

    return protein_path
