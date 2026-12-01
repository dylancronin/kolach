"""DeepKOALA search and annotation wrapper for kolach.

This module delegates inference and processing directly to the official
DeepKOALA package (zhaoxi120/deepkoala), managing database downloads from
GenomeNet and linking them for upstream model loading.
"""
import importlib.util
import json
import os
from pathlib import Path
import re
import shutil
import tempfile
from urllib.error import HTTPError
from urllib.request import urlopen

from kolach.utils.download import download_atomic
from kolach.utils.tables import read_table, write_table

REFERENCE = "https://github.com/zhaoxi120/deepkoala"
BASE_URL = "https://www.genome.jp/ftp/db/deepkoala/"
MISSING_DEEPKOALA = (
    "The 'deepkoala' package is not installed. "
    f"Please install it using: pip install git+{REFERENCE}.git"
)


def get_available_releases():
    """Retrieve available release dates (YYYYMM) from GenomeNet."""
    pattern = re.compile(r'href="(\d{6})/"')
    with urlopen(BASE_URL, timeout=60) as response:
        html = response.read().decode("utf-8")
    releases = sorted(set(pattern.findall(html)))
    if not releases:
        raise ValueError("Could not find any DeepKOALA releases at GenomeNet.")
    return releases


def setup_resources_link(database_dir, release):
    """Point deepkoala's expected resources directory at our downloaded model files.

    Only ever replaces symlinks; a real directory at the target path is *never*
    deleted automatically. If a real directory occupies the target and is not the
    requested model source, fail visibly rather than destroy user data. Failures to
    create the link (e.g. read-only site-packages) also surface instead of being
    silently swallowed.

    Args:
        database_dir: Base directory containing the deepkoala release subdirectory.
        release: DeepKOALA release identifier (YYYYMM string).

    Raises:
        ImportError: If the deepkoala package is not installed.
        FileNotFoundError: If the requested model source directory does not exist.
        RuntimeError: If the target path is a real directory that cannot be safely
            linked, or the link cannot otherwise be established.
    """
    try:
        import deepkoala
    except ImportError as e:
        raise ImportError(MISSING_DEEPKOALA) from e

    deepkoala_pkg_dir = Path(deepkoala.__file__).resolve().parent
    resources_dir = deepkoala_pkg_dir.parent / "resources"
    source_dir = Path(database_dir).expanduser().resolve() / str(release)
    target_link = resources_dir / str(release)

    if not source_dir.is_dir():
        raise FileNotFoundError(
            f"DeepKOALA model directory not found: '{source_dir}'. "
            "Run 'kolach download --databases deepkoala' first."
        )

    try:
        resources_dir.mkdir(parents=True, exist_ok=True)
    except OSError as e:
        raise RuntimeError(
            f"Cannot create deepkoala resources directory '{resources_dir}': {e}"
        ) from e

    if target_link.is_symlink():
        # Symlink may be safely replaced if it does not already point at our source
        if target_link.resolve() != source_dir.resolve():
            # Replace the link atomically: per-genome DeepKOALA jobs can run at the
            # same time, and unlink-then-create would make the slower one fail.
            staged = target_link.with_name(f".{target_link.name}.{os.getpid()}")
            staged.unlink(missing_ok=True)
            staged.symlink_to(source_dir, target_is_directory=True)
            os.replace(staged, target_link)
        return

    if target_link.exists():
        if target_link.resolve() == source_dir.resolve():
            return
        raise RuntimeError(
            f"'{target_link}' already exists as a real directory and is not the "
            f"requested model source '{source_dir}'. Refusing to delete a real "
            "directory automatically; remove it manually or choose a different "
            "database directory."
        )

    try:
        target_link.symlink_to(source_dir, target_is_directory=True)
    except FileExistsError:
        # Another kolach process created the link concurrently; accept it only if
        # it points at the same model source.
        if target_link.resolve() != source_dir.resolve():
            raise RuntimeError(
                f"'{target_link}' was created concurrently and does not point at "
                f"the requested model source '{source_dir}'."
            )
    except OSError as e:
        raise RuntimeError(
            f"Cannot link deepkoala resources '{target_link}' -> '{source_dir}': {e}"
        ) from e


def resolve_release(release="latest"):
    """Resolve 'latest' or a YYYYMM tag against the releases published on GenomeNet."""
    release = str(release)
    available = get_available_releases()
    if release == "latest":
        return available[-1]
    if release in available:
        return release
    raise ValueError(
        f"Release '{release}' not found on GenomeNet. Available releases: {', '.join(available)}"
    )


def check_dependencies():
    """Fail fast when the upstream deepkoala package is not importable."""
    if importlib.util.find_spec("deepkoala") is None:
        raise ImportError(MISSING_DEEPKOALA)


def download_deepkoala(directory, release="latest"):
    """Download DeepKOALA model weights and configs from GenomeNet."""
    download_release(directory, resolve_release(release))


def download_release(directory, selected_release):
    """Download an already-resolved DeepKOALA release (YYYYMM) from GenomeNet."""
    directory = Path(directory)
    directory.mkdir(parents=True, exist_ok=True)

    release_dir = directory / selected_release
    release_dir.mkdir(parents=True, exist_ok=True)
    release_url = f"{BASE_URL}{selected_release}/"

    manifest = {
        "method_reference": REFERENCE,
        "release": selected_release,
        "downloads": {}
    }

    # Core files to fetch
    file_specs = [
        ("evaluation.csv", ["evaluation.csv"]),
        ("ko_config_full.json", ["ko_config_full.json"]),
        ("weights_full.pt", ["weights_full.pt"]),
        ("ko_config_frag.json", ["ko_config_fragment.json", "ko_config_frag.json"]),
        ("weights_frag.pt", ["weights_fragment.pt", "weights_frag.pt"]),
    ]

    for target_name, candidates in file_specs:
        downloaded = False
        target_path = release_dir / target_name
        for cand in candidates:
            url = f"{release_url}{cand}"
            try:
                sha256 = download_atomic(url, target_path)
                manifest["downloads"][target_name] = {"url": url, "sha256": sha256}
                downloaded = True

                # If downloaded as frag/fragment, ensure both aliases exist
                if "frag" in target_name:
                    alt_name = target_name.replace("_frag", "_fragment")
                    alt_path = release_dir / alt_name
                    if not alt_path.exists():
                        try:
                            alt_path.symlink_to(target_path.name)
                        except Exception:
                            shutil.copy2(target_path, alt_path)
                break
            except HTTPError as e:
                if e.code == 404:
                    continue
                raise

        if not downloaded:
            raise RuntimeError(f"Failed to download required DeepKOALA file: {target_name} from {release_url}")

    (release_dir / "manifest.json").write_text(json.dumps(manifest, indent=2) + "\n")
    setup_resources_link(directory, selected_release)


def csv_to_tsv(csv_path, tsv_path) -> None:
    """Rewrite DeepKOALA's CSV product as a TSV, cell for cell (an empty product stays empty)."""
    if Path(csv_path).stat().st_size == 0:
        Path(tsv_path).write_text("", encoding="utf-8")
        return
    table = read_table(csv_path, sep=",", encoding="utf-8")
    write_table(table, tsv_path)


def annotate(args, output_file):
    """Run upstream DeepKOALA inference directly."""
    try:
        from deepkoala.infer import inference
    except ImportError as e:
        raise ImportError(MISSING_DEEPKOALA) from e

    db_dir = Path(args.database_dir).expanduser().resolve() / "deepkoala"
    release = str(getattr(args, "deepkoala_release", "latest"))

    # If release is latest, find highest YYYYMM in db_dir
    pat = re.compile(r"^\d{6}$")
    if not db_dir.is_dir():
        raise FileNotFoundError(
            f"No DeepKOALA model directory found in {db_dir}. Run 'kolach download --databases deepkoala' first."
        )
    local_releases = [p.name for p in db_dir.iterdir() if p.is_dir() and pat.match(p.name)]
    if not local_releases:
        raise FileNotFoundError(
            f"No DeepKOALA model directory found in {db_dir}. Run 'kolach download --databases deepkoala' first."
        )

    resolved_release = max(local_releases) if release == "latest" else release
    setup_resources_link(db_dir, resolved_release)

    output_path = Path(output_file).expanduser().resolve()
    output_path.parent.mkdir(parents=True, exist_ok=True)

    threads = getattr(args, "threads", 1)
    num_workers = min(max(threads, 1), 4)

    with tempfile.NamedTemporaryFile(prefix="deepkoala_out_", suffix=".csv", delete=False) as tmp:
        tmp_csv = tmp.name

    try:
        inference(
            input_path=str(Path(args.protein_fasta).expanduser().resolve()),
            output_path=tmp_csv,
            model=getattr(args, "deepkoala_model", "full"),
            date=resolved_release,
            batch_size=getattr(args, "batch_size", 64),
            num_workers=num_workers,
            detail=getattr(args, "detail", True),
            device=getattr(args, "device", "auto"),
        )

        csv_to_tsv(tmp_csv, output_path)

    finally:
        Path(tmp_csv).unlink(missing_ok=True)
