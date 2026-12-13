"""Discover annotation assets without importing the annotation executables."""
from dataclasses import dataclass
from pathlib import Path
import re

ANNOTATION_DATABASE_FILES = ("eggnog.db", "eggnog.taxa.db")
DIAMOND_DATABASE = "eggnog_proteins.dmnd"
MMSEQS_DIRECTORY = "mmseqs"
MMSEQS_SUFFIXES = ("", ".index", ".dbtype", "_h", "_h.index", "_h.dbtype")


def database_file_present(path: Path) -> bool:
    return path.is_file() and path.stat().st_size > 0


def mmseqs_database(directory: Path) -> Path | None:
    """Find the upstream MMseqs database or the older flat Kolach path."""
    for name in (f"{MMSEQS_DIRECTORY}/mmseqs.db", "eggnog.db.mmseqs"):
        prefix = directory / name
        if all(database_file_present(Path(f"{prefix}{suffix}")) for suffix in MMSEQS_SUFFIXES):
            return prefix
    return None


@dataclass(frozen=True)
class EggnogAssets:
    directory: Path
    missing: tuple[str, ...]
    diamond: bool
    mmseqs: Path | None

    @property
    def modes(self) -> list[str]:
        if self.missing:
            return []
        return [name for name, available in (("diamond", self.diamond), ("mmseqs", self.mmseqs)) if available]

    def search_files(self, mode: str) -> list[Path]:
        if mode == "diamond":
            return [self.directory / DIAMOND_DATABASE] if self.diamond else []
        if mode == "mmseqs" and self.mmseqs:
            return [Path(f"{self.mmseqs}{suffix}") for suffix in MMSEQS_SUFFIXES]
        return []

    def inputs(self, mode: str) -> list[str]:
        files = self.search_files(mode)
        missing = list(self.missing)
        if not files:
            missing.append(DIAMOND_DATABASE if mode == "diamond" else "a complete MMseqs database")
        if missing:
            raise ValueError(
                f"Incomplete eggNOG database in {self.directory}: missing or empty {', '.join(missing)}. "
                "Move aside any empty files before retrying the download."
            )
        required = [self.directory / name for name in ANNOTATION_DATABASE_FILES]
        optional = [self.directory / name for name in
                    ("eggnog.db.fieldpresence.bin", "eggnog.db.taxids.bin", "eggnog.taxa.db.traverse.pkl", "go-basic.obo")]
        files.extend(path for path in optional if path.is_file())
        return [str(path) for path in required + files]


def inspect_eggnog(directory: Path) -> EggnogAssets:
    missing = tuple(name for name in ANNOTATION_DATABASE_FILES if not database_file_present(directory / name))
    return EggnogAssets(directory, missing, database_file_present(directory / DIAMOND_DATABASE),
                        mmseqs_database(directory))


def downloaded_databases(database_dir, deepkoala_release="latest", eggnog_mode="diamond") -> list:
    """Annotation databases present in database_dir that the given settings can run.

    Each check mirrors what the annotate step reads, so an auto-selected
    database never fails mid-workflow for want of files.
    """
    root = Path(database_dir).expanduser()
    found = []
    kofam = root / "kofam"
    if (kofam / "profiles.hmm").is_file() and (kofam / "ko_list").is_file():
        found.append("kofam")
    eggnog = root / "eggnog"
    if eggnog_mode in inspect_eggnog(eggnog).modes:
        found.append("eggnog")
    # manifest.json is written last, so an interrupted download (an empty
    # YYYYMM directory) does not count. "latest" picks the newest local
    # release directory, so that one must be complete.
    deepkoala = root / "deepkoala"
    releases = sorted(child.name for child in deepkoala.iterdir()
                      if child.is_dir() and re.fullmatch(r"\d{6}", child.name)) if deepkoala.is_dir() else []
    release = releases[-1] if releases and str(deepkoala_release) == "latest" else str(deepkoala_release)
    if (deepkoala / release / "manifest.json").is_file():
        found.append("deepkoala")
    dbcan = root / "dbcan"
    if dbcan.is_dir():
        from kolach.methods.dbcan import ASSETS

        if all((dbcan / name).is_file() for name in ASSETS):
            found.append("dbcan")
    return found
