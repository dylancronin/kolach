"""eggNOG search and annotation wrapper for kolach.

This module provides annotation using eggNOG-mapper (emapper.py), mapping
proteins to eggNOG orthologous groups and KEGG Orthologies (KOs).
"""
import fcntl
import importlib.util
import os
from pathlib import Path
import shutil
import subprocess
import sys
import sysconfig
import tempfile

REFERENCE = "https://github.com/eggnogdb/eggnog-mapper"
ANNOTATION_DATABASE_FILES = ("eggnog.db", "eggnog.taxa.db")
DIAMOND_DATABASE = "eggnog_proteins.dmnd"
MMSEQS_COMPLETE = ".mmseqs_download_complete"
MMSEQS_DIRECTORY = "mmseqs"
MMSEQS_STAGE_PREFIX = ".mmseqs-download-"
MMSEQS_LOCK = ".mmseqs-download.lock"


def database_file_present(path: Path) -> bool:
    return path.is_file() and path.stat().st_size > 0


def mmseqs_database(directory: Path) -> Path | None:
    """Find the upstream MMseqs database or the older flat Kolach path."""
    for name in (f"{MMSEQS_DIRECTORY}/mmseqs.db", "eggnog.db.mmseqs"):
        prefix = directory / name
        suffixes = ("", ".index", ".dbtype", "_h", "_h.index", "_h.dbtype")
        if all(database_file_present(Path(f"{prefix}{suffix}")) for suffix in suffixes):
            return prefix
    return None


def _package_data_dir():
    """Directory eggnog-mapper resolves as its default DATA_PATH.

    eggnog-mapper sets DATA_PATH to '<parent of the eggnogmapper package>/data',
    which is normally site-packages/data. Fall back to this interpreter's purelib
    directory when the package cannot be located.
    """
    try:
        spec = importlib.util.find_spec("eggnogmapper")
    except (ImportError, ValueError):
        spec = None
    if spec is not None and spec.origin:
        return Path(spec.origin).resolve().parent.parent / "data"
    return Path(sysconfig.get_paths()["purelib"]) / "data"


def ensure_package_data_dir():
    """Create eggnog-mapper's expected site-packages/data directory if missing.

    eggnog-mapper v3 expects a 'data' directory next to its package; some installs
    do not create it, which breaks downloads. Best effort — failures are ignored
    because this is an upstream environment quirk unrelated to kolach's logic.
    """
    try:
        data_dir = _package_data_dir()
        data_dir.mkdir(parents=True, exist_ok=True)
        return data_dir
    except OSError:
        return None


def download_mmseqs_database(directory: Path) -> None:
    """Install the pinned MMseqs bundle after verifying a staged copy."""
    if mmseqs_database(directory) is not None:
        return

    ensure_package_data_dir()
    # Downloads into one directory take turns, so any staging directory left when the
    # lock is acquired belongs to a download that was killed and can be removed.
    # POSIX (lockf) locks hold across nodes on GPFS; flock locks only hold on one node.
    fd = os.open(directory / MMSEQS_LOCK, os.O_RDWR | os.O_CREAT, 0o664)
    try:
        os.fchmod(fd, 0o664)  # Group-writable despite the umask, for shared database directories.
    except OSError:
        pass  # Another user's lock file that is already writable here.
    with os.fdopen(fd, "r+b") as lock:
        try:
            fcntl.lockf(lock, fcntl.LOCK_EX | fcntl.LOCK_NB)
        except OSError:
            print(f"Waiting for another eggNOG MMseqs2 download into {directory} to finish...",
                  file=sys.stderr, flush=True)
            fcntl.lockf(lock, fcntl.LOCK_EX)
        if mmseqs_database(directory) is not None:
            return  # Another download completed while this one waited.
        for stale in directory.glob(f"{MMSEQS_STAGE_PREFIX}*"):
            if stale.is_dir() and not stale.is_symlink():
                try:
                    shutil.rmtree(stale)
                except OSError as exc:  # e.g. another user's private staging directory
                    print(f"Could not remove stale eggNOG MMseqs2 staging directory {stale}: {exc}",
                          file=sys.stderr, flush=True)
        _download_mmseqs_staged(directory)


def _download_mmseqs_staged(directory: Path) -> None:
    """Run the upstream MMseqs download in a staging directory, then move it into place."""
    with tempfile.TemporaryDirectory(prefix=MMSEQS_STAGE_PREFIX, dir=directory) as tmp:
        stage = Path(tmp)
        # The upstream downloader skips these shared assets when they already exist.
        # A fresh MMseqs directory lets it retry an interrupted extraction.
        for name in (*ANNOTATION_DATABASE_FILES, "go-basic.obo"):
            source = directory / name
            if source.is_file():
                (stage / name).symlink_to(source.resolve())

        subprocess.run(
            ["download_eggnog_data.py", "-y", "-D", "-M", "--release", "3.0", "--data_dir", str(stage)],
            env={**os.environ, "EGGNOG_DATA_DIR": str(stage)},
            check=True,
        )
        staged_mmseqs = stage / MMSEQS_DIRECTORY
        staged_db = mmseqs_database(stage)
        if staged_db is None or staged_db.parent != staged_mmseqs:
            raise RuntimeError(
                f"eggNOG MMseqs2 database was not found after running download_eggnog_data.py -M for {directory}; "
                "upstream may not publish it for this release."
            )
        target = directory / MMSEQS_DIRECTORY
        if target.is_symlink():
            raise RuntimeError(f"Incomplete eggNOG MMseqs2 directory is a symlink: {target}")
        target.mkdir(exist_ok=True)
        for asset in staged_mmseqs.iterdir():
            asset.replace(target / asset.name)
        if mmseqs_database(directory) is None:
            raise RuntimeError(f"Installed eggNOG MMseqs2 database is incomplete: {target}")


def _optional(value):
    """Treat None, '' and the string 'none' (any case) as an unset option."""
    if value is None or str(value).strip().lower() in ("none", ""):
        return None
    return value


def check_dependencies():
    """Fail fast when the eggNOG-mapper executable is unavailable."""
    if not shutil.which("emapper.py"):
        raise FileNotFoundError(
            "The 'emapper.py' executable was not found in PATH. "
            "Please install eggnog-mapper (e.g. conda install -c bioconda eggnog-mapper) "
            "or ensure your conda environment is activated."
        )


def annotate(args, output_file):
    """Run upstream eggNOG-mapper (emapper.py) on protein sequences.

    Args:
        args: Namespace containing:
            - database_dir: Base directory containing databases
            - protein_fasta: Input protein FASTA file
            - threads: Number of CPUs / threads
            - eggnog_mode: Search mode (diamond, mmseqs)
            - eggnog_sensmode: Sensitivity mode for diamond (or None for eggNOG default)
            - eggnog_temp_dir: Base directory for temporary files (or None for system default)
            - eggnog_dmnd_block_size: DIAMOND block size in billions of sequence letters (or None)
            - eggnog_dmnd_index_chunks: Number of chunks for processing DIAMOND seed index (or None)
        output_file: Path to destination TSV output file.
    """
    check_dependencies()

    db_dir = Path(args.database_dir).expanduser().resolve() / "eggnog"
    if not db_dir.is_dir():
        raise FileNotFoundError(
            f"No eggNOG database directory found at {db_dir}. "
            "Please run 'kolach download --databases eggnog' first."
        )

    if not any(db_dir.iterdir()):
        raise FileNotFoundError(
            f"The eggNOG database directory at {db_dir} is empty. "
            "Please run 'kolach download --databases eggnog' first."
        )

    mode = getattr(args, "eggnog_mode", "diamond")
    mmseqs_db = mmseqs_database(db_dir) if mode == "mmseqs" else None
    if mode == "mmseqs" and mmseqs_db is None:
        raise FileNotFoundError(
            f"eggNOG MMseqs database not found in {db_dir}. The MMseqs search mode "
            "requires the complete eggNOG MMseqs2 database and index, which are "
            "not part of the default DIAMOND download. Download the MMseqs database and "
            "place it in the eggNOG database directory, or use --eggnog-mode diamond."
        )

    output_path = Path(output_file).expanduser().resolve()
    output_path.parent.mkdir(parents=True, exist_ok=True)

    ensure_package_data_dir()

    base_tmp_dir = _optional(getattr(args, "eggnog_temp_dir", None))
    if base_tmp_dir is not None:
        base_tmp_dir = str(Path(base_tmp_dir).expanduser().resolve())
        Path(base_tmp_dir).mkdir(parents=True, exist_ok=True)

    threads = getattr(args, "threads", 1)
    sensmode = _optional(getattr(args, "eggnog_sensmode", None))

    block_size = _optional(getattr(args, "eggnog_dmnd_block_size", None))
    if block_size is not None:
        block_size = float(block_size)
        if block_size <= 0:
            raise ValueError(f"eggnog_dmnd_block_size must be positive, got {block_size}")

    index_chunks = _optional(getattr(args, "eggnog_dmnd_index_chunks", None))
    if index_chunks is not None:
        index_chunks = int(index_chunks)
        if index_chunks <= 0:
            raise ValueError(f"eggnog_dmnd_index_chunks must be a positive integer, got {index_chunks}")

    with tempfile.TemporaryDirectory(prefix="kolach_eggnog_", dir=base_tmp_dir) as tmp_dir:
        tmp_dir_path = Path(tmp_dir)
        output_prefix = "eggnog_res"

        cmd = [
            "emapper.py",
            "-i", str(Path(args.protein_fasta).expanduser().resolve()),
            "--itype", "proteins",
            "-m", mode,
            "--data_dir", str(db_dir),
            "--cpu", str(threads),
            "-o", output_prefix,
            "--output_dir", str(tmp_dir_path),
            "--temp_dir", str(tmp_dir_path),
            "--override",
        ]

        if mode == "diamond":
            if sensmode is not None:
                cmd.extend(["--dmnd_sensmode", str(sensmode)])
            if block_size is not None:
                cmd.extend(["--dmnd_block_size", str(block_size)])
            if index_chunks is not None:
                cmd.extend(["--dmnd_index_chunks", str(index_chunks)])
        elif mmseqs_db is not None:
            cmd.extend(["--mmseqs_db", str(mmseqs_db)])

        env = os.environ.copy()
        env["EGGNOG_DATA_DIR"] = str(db_dir)

        result = subprocess.run(cmd, env=env)
        if result.returncode != 0:
            raise RuntimeError(f"emapper.py failed with return code {result.returncode}")

        annotations_file = tmp_dir_path / f"{output_prefix}.emapper.annotations"
        if not annotations_file.exists():
            raise FileNotFoundError(
                f"Expected emapper output file {annotations_file} was not generated."
            )

        with open(annotations_file, "r", encoding="utf-8") as in_f, open(
            output_path, "w", encoding="utf-8", newline=""
        ) as out_f:
            for line in in_f:
                if line.startswith("##"):
                    continue
                if line.startswith("#query"):
                    line = line[1:]
                out_f.write(line)
