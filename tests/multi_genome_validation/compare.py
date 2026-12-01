"""Check that multi-genome annotate gives each genome exactly its solo results.

For each mode (proteins, genomes): every file a solo run writes must exist in
the together run's genomes/<name>/ with identical bytes (the specialisation
metadata JSON is compared after mapping the solo run's paths to the together
run's; GraftM's .log is only required to exist). The combined tables must be the per-genome tables concatenated, with
`<genome>__` prefixed gene IDs, and the gene-genome map must match. Each
kolach_run.json must hash the files as they are.

Usage: python compare.py OUTPUT_DIR   (exit status 1 on any difference)
"""
import csv
import hashlib
import json
from pathlib import Path
import sys

SKIP = {"kolach_run.json"}
GENE_TABLES = ("kolach_annotations.tsv", "kolach_evidence.tsv")
GENOME_TABLES = ("kolach_product_refined.tsv", "kolach_specialisations.tsv", "kolach_metabolic_pathways.tsv",
                 "kolach_specialisation_assessment.tsv", "kolach_cazy_substrates.tsv", "kolach_kegg_modules.tsv",
                 "kolach_kegg_module_matrix.tsv")


def files(directory: Path) -> set[str]:
    """Output files of one run, relative to it; hidden files and Snakemake state are not outputs."""
    return {str(path.relative_to(directory)) for path in directory.rglob("*")
            if path.is_file() and not any(part.startswith(".") for part in path.relative_to(directory).parts)
            and path.name not in SKIP}


def rows(path: Path) -> list[list[str]]:
    with open(path, newline="", encoding="utf-8") as handle:
        return list(csv.reader(handle, delimiter="\t"))


def same_metadata(alone: Path, together: Path, alone_dir: Path, together_dir: Path) -> bool:
    text = alone.read_text(encoding="utf-8").replace(str(alone_dir.resolve()), str(together_dir.resolve()))
    return json.loads(text) == json.loads(together.read_text(encoding="utf-8"))


def check_manifest(run_dir: Path, problems: list) -> None:
    """Every output is listed with its checksum, and every listed output exists."""
    manifest = json.loads((run_dir / "kolach_run.json").read_text(encoding="utf-8"))
    unlisted = files(run_dir) - set(manifest["outputs"])
    if unlisted:
        problems.append(f"{run_dir}: outputs missing from the manifest: {sorted(unlisted)}")
    for name, record in manifest["outputs"].items():
        if record is None:
            problems.append(f"{run_dir}: manifest lists missing output {name}")
        elif hashlib.sha256((run_dir / name).read_bytes()).hexdigest() != record["sha256"]:
            problems.append(f"{run_dir}: manifest checksum differs for {name}")


def compare_mode(out: Path, mode: str, problems: list) -> dict:
    together = out / f"{mode}_together"
    alone_root = out / f"{mode}_alone"
    names = sorted(path.name for path in alone_root.iterdir())
    summary = {"genomes": names, "files_compared": 0, "genes": 0}
    for name in names:
        alone, mine = alone_root / name, together / "genomes" / name
        expected, found = files(alone), files(mine)
        if expected != found:
            problems.append(f"{mode}/{name}: files differ: only alone {sorted(expected - found)}, "
                            f"only together {sorted(found - expected)}")
        for relative in sorted(expected & found):
            a, b = alone / relative, mine / relative
            if relative.endswith(".log"):  # GraftM's run log: paths and times, not results
                summary.setdefault("logs_not_compared", []).append(f"{name}/{relative}")
                continue
            identical = (same_metadata(a, b, alone, mine) if a.name == "kolach_specialisation_metadata.json"
                         else a.read_bytes() == b.read_bytes())
            summary["files_compared"] += 1
            if not identical:
                problems.append(f"{mode}/{name}: {relative} differs")
        check_manifest(alone, problems)

    # Combined tables use the same relative paths as the per-genome tables.
    top = {name for name in files(together) if not name.startswith("genomes/")}
    solo_files = files(alone_root / names[0])
    table_paths = {Path(path).name: path for path in solo_files if Path(path).name in (*GENE_TABLES, *GENOME_TABLES)}
    map_path = Path(table_paths["kolach_annotations.tsv"]).with_name("kolach_gene_genome_map.tsv")
    combined = {*table_paths.values(), map_path.as_posix()}
    if top != combined:
        problems.append(f"{mode}: top-level files {sorted(top)} != combined tables {sorted(combined)}")
    if {path.name for path in (together / "genomes").iterdir()} != set(names):
        problems.append(f"{mode}: genomes/ does not hold exactly {names}")

    # Combined tables, byte for byte: per-genome records with <genome>__ prefixed
    # (the inputs' gene IDs need no quoting), then parsed, as a second check.
    for name in GENE_TABLES:
        table = table_paths[name]
        expected_bytes = b""
        for index, genome in enumerate(names):
            lines = (together / "genomes" / genome / table).read_bytes().splitlines(keepends=True)
            expected_bytes += (lines[0] if index == 0 else b"") + b"".join(
                genome.encode() + b"__" + line for line in lines[1:])
        if (together / table).read_bytes() != expected_bytes:
            problems.append(f"{mode}: combined {table} differs byte for byte from the prefixed tables")
    for name in GENE_TABLES:
        table = table_paths[name]
        expected = None
        for genome in names:
            part = rows(together / "genomes" / genome / table)
            expected = expected or [part[0]]
            expected += [[f"{genome}__{row[0]}", *row[1:]] for row in part[1:]]
        if rows(together / table) != expected:
            problems.append(f"{mode}: combined {table} is not the prefixed concatenation")
        if name == "kolach_annotations.tsv":
            summary["genes"] = len(expected) - 1
            gene_map = [["gene_id", "genome", "source_gene_id"]] + [
                [f"{genome}__{row[0]}", genome, row[0]]
                for genome in names for row in rows(together / "genomes" / genome / table)[1:]]
            if rows(together / map_path) != gene_map:
                problems.append(f"{mode}: kolach_gene_genome_map.tsv does not match the annotations")
    for name in GENOME_TABLES:
        if name not in table_paths:
            continue
        table = table_paths[name]
        parts = [rows(together / "genomes" / name / table) for name in names]
        if rows(together / table) != parts[0][:1] + [row for part in parts for row in part[1:]]:
            problems.append(f"{mode}: combined {table} is not the concatenation")
        summary.setdefault("combined_genome_tables", []).append(table)
    check_manifest(together, problems)
    return summary


def main(out):
    out = Path(out)
    problems = []
    report = {mode: compare_mode(out, mode, problems) for mode in ("proteins", "genomes")
              if (out / f"{mode}_together").is_dir()}
    print(json.dumps({"summary": report, "problems": problems}, indent=2))
    return 1 if problems else 0


if __name__ == "__main__":
    sys.exit(main(sys.argv[1]))
