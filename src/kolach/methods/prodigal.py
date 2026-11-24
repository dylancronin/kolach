"""Parallel prokaryotic gene prediction via pprodigal (-p meta)."""
import gzip
import math
from pathlib import Path
import shutil
import subprocess
import tempfile

EXECUTABLES = ("pprodigal", "prodigal")
DEFAULT_MAX_CHUNKSIZE = 2000


def check_dependencies():
    """Fail before launching the workflow when pprodigal or prodigal is missing."""
    for executable in EXECUTABLES:
        if not shutil.which(executable):
            raise FileNotFoundError(
                f"The '{executable}' executable was not found in PATH. "
                "Please install prodigal and pprodigal (e.g. `conda install -c bioconda prodigal` "
                "and `pip install pprodigal`)."
            )


def _is_gzipped(path: Path) -> bool:
    return path.suffix.lower() in (".gz", ".gzip")


def _count_sequences(fasta_path: Path) -> int:
    count = 0
    with open(fasta_path, "r", encoding="utf-8", errors="replace") as handle:
        for line in handle:
            if line.startswith(">"):
                count += 1
    return count


def _count_gff_sequences(gff_path: Path) -> int:
    if not gff_path.is_file():
        return 0
    with open(gff_path, "r", encoding="utf-8", errors="replace") as handle:
        return sum(1 for line in handle if line.startswith("# Sequence Data:"))


def _write_without_stops(source: Path, target: Path) -> None:
    """Copy prodigal proteins, dropping the terminal '*' stop codon.

    DeepKOALA maps '*' to its <unk> token, so a trailing stop would change its
    input relative to stop-free protein FASTAs (e.g. anvi'o exports).
    """
    if not source.is_file():
        raise FileNotFoundError(f"pprodigal wrote no protein FASTA ('{source.name}').")
    with open(source, "r", encoding="utf-8", errors="replace") as src, \
            open(target, "w", encoding="utf-8") as dst:
        for line in src:
            if not line.startswith(">"):
                line = line.rstrip("\r\n").rstrip("*")
                if not line:
                    continue
                line += "\n"
            dst.write(line)


def resolve_chunksize(num_sequences: int, threads: int, chunksize=None) -> int:
    """Choose pprodigal -C: explicit value, or evenly split contigs across threads (capped at 2000)."""
    if chunksize is not None and str(chunksize) not in ("", "None"):
        value = int(chunksize)
        if value <= 0:
            raise ValueError(f"prodigal chunksize must be positive, got {chunksize}")
        return value
    tasks = max(1, int(threads))
    if num_sequences <= 0:
        return 1
    return max(1, min(DEFAULT_MAX_CHUNKSIZE, math.ceil(num_sequences / tasks)))


def predict_genes(genome_fasta, protein_fasta, gff_output=None, fna_output=None, threads=1, chunksize=None):
    """Run pprodigal in metagenomic mode (-p meta) to predict proteins from a genome FASTA.

    Args:
        genome_fasta: Path to input nucleotide FASTA (plain or .gz).
        protein_fasta: Path for predicted protein FASTA (-a).
        gff_output: Optional path for GFF gene coordinates (-o / -f gff).
        fna_output: Optional path for predicted gene nucleotide FASTA (-d).
        threads: Number of parallel Prodigal worker tasks (-T).
        chunksize: Sequences per pprodigal chunk (-C). When None, auto-sized to
            ceil(num_contigs / threads) capped at 2000 so single genomes still
            parallelize across threads.
    """
    check_dependencies()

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

    tasks = max(1, int(threads))

    with tempfile.TemporaryDirectory(prefix="kolach_pprodigal_") as tmpdir:
        tmp = Path(tmpdir)
        input_path = genome_path
        if _is_gzipped(genome_path):
            input_path = tmp / "genome.fna"
            with gzip.open(genome_path, "rb") as src, open(input_path, "wb") as dst:
                shutil.copyfileobj(src, dst)

        num_sequences = _count_sequences(input_path)
        if num_sequences == 0:
            raise ValueError(f"Genome FASTA '{genome_fasta}' contains no sequences.")
        resolved_chunksize = resolve_chunksize(num_sequences, tasks, chunksize)

        # pprodigal writes into the final paths; keep raw output in tmp so a
        # failed run never leaves a plausible-looking protein FASTA behind.
        raw_proteins = tmp / "proteins.faa"
        raw_gff = tmp / "genes.gff"
        # pprodigal passes -q to each prodigal itself and has no -q option
        # (argparse would reject it). GFF is always written: it is how the
        # run is checked for completeness below.
        cmd = [
            "pprodigal",
            "-i", str(input_path),
            "-a", str(raw_proteins),
            "-o", str(raw_gff),
            "-f", "gff",
            "-p", "meta",
            "-T", str(tasks),
            "-C", str(resolved_chunksize),
        ]
        raw_fna = tmp / "genes.fna"
        if fna_path is not None:
            cmd += ["-d", str(raw_fna)]

        subprocess.run(cmd, check=True)

        # pprodigal never checks its worker threads, and prodigal stops at an
        # empty sequence, so a short run can still exit 0. Prodigal writes one
        # "# Sequence Data:" header per input sequence it processed.
        reported = _count_gff_sequences(raw_gff)
        if reported != num_sequences:
            raise ValueError(
                f"pprodigal processed {reported} of {num_sequences} sequences in '{genome_fasta}' "
                "(a prodigal worker failed, or the FASTA has an empty sequence)."
            )

        _write_without_stops(raw_proteins, protein_path)
        if gff_path is not None:
            shutil.copyfile(raw_gff, gff_path)
        if fna_path is not None:
            shutil.copyfile(raw_fna, fna_path)

    if protein_path.stat().st_size == 0:
        raise ValueError(f"pprodigal predicted no proteins from '{genome_fasta}'.")

    return protein_path
