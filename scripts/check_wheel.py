"""Smoke-test a wheel installed with pip --target outside the checkout."""
from pathlib import Path
import sys


def main(target: Path) -> None:
    sys.path.insert(0, str(target))
    import kolach
    from kolach.cli import build_parser

    installed = Path(kolach.__file__).resolve().parent
    if installed != target / "kolach":
        raise RuntimeError(f"Imported {installed} instead of the installed wheel")
    build_parser().parse_args(["check"])
    source = Path(__file__).resolve().parents[1] / "src/kolach"
    for tree in ("workflows", "metabolism/data", "report/data"):
        for original in (source / tree).rglob("*"):
            if original.is_file() and "__pycache__" not in original.parts:
                packaged = installed / original.relative_to(source)
                if packaged.read_bytes() != original.read_bytes():
                    raise ValueError(f"Incorrect wheel resource {packaged}")
    print(f"Verified installed kolach {kolach.package_version()} in {installed}")


if __name__ == "__main__":
    main(Path(sys.argv[1]).resolve())
