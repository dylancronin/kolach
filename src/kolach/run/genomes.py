"""Input genomes for `kolach annotate`: naming, expansion and combined tables.

One FASTA is annotated as given. With several FASTAs (or a directory of them),
each genome is annotated on its own, by the same rules and settings as a run on
that FASTA alone, so its results do not depend on the other genomes. Finished
tables are then combined into the run's `annotations/` and `metabolism/`
directories: combined gene tables carry `<genome>__<gene>` IDs alongside
embedded `genome` and `source_gene_id` columns.
"""
import csv
import hashlib
import json
from pathlib import Path
import re

from kolach.run.layout import ANNOTATIONS, output_path, read_path

FASTA_SUFFIXES = (".faa", ".fa", ".fasta", ".fas", ".fna", ".ffn", ".frn", ".fn", ".pep", ".aa", ".prot", ".protein")
COMPRESSED_SUFFIXES = (".gz", ".gzip")
GENE_ID_SEPARATOR = "__"
MARKERS_TABLE = "kolach_graftm_markers.tsv"
# Per-genome tables combined with prefixed gene IDs (first column gene_id).
GENE_TABLES = (ANNOTATIONS, "kolach_evidence.tsv")
# Per-genome specialisation tables combined as they are (one block of rows per genome).
GENOME_TABLES = (
    "kolach_product_refined.tsv", "kolach_specialisations.tsv", "kolach_metabolic_pathways.tsv",
    "kolach_specialisation_assessment.tsv", "kolach_cazy_substrates.tsv", "kolach_kegg_modules.tsv",
    "kolach_kegg_module_matrix.tsv",
)


def genome_name(fasta) -> str:
    """Genome name from the FASTA file name: drop .gz, then one FASTA suffix."""
    name = Path(fasta).name
    if name.lower().endswith(COMPRESSED_SUFFIXES):
        name = name.rsplit(".", 1)[0]
    stem, dot, suffix = name.rpartition(".")
    if dot and stem and f".{suffix.lower()}" in FASTA_SUFFIXES:
        name = stem
    return name


def is_fasta_name(path) -> bool:
    """Whether a file name has a FASTA suffix, optionally followed by .gz/.gzip."""
    name = Path(path).name.lower()
    if name.endswith(COMPRESSED_SUFFIXES):
        name = name.rsplit(".", 1)[0]
    return name.endswith(FASTA_SUFFIXES)


def expand_inputs(paths) -> list[Path]:
    """Input FASTAs: files as given, directories as their FASTA files (sorted, not recursive).

    Hidden files in a directory (e.g. macOS `._mag.faa`) are skipped. Paths
    that are not directories are kept without checking that they exist, so the
    caller reports a missing file with its own message.
    """
    expanded = []
    for item in paths:
        path = Path(item).expanduser()
        if path.is_dir():
            found = sorted((child for child in path.iterdir()
                            if child.is_file() and not child.name.startswith(".") and is_fasta_name(child)),
                           key=lambda child: child.name)
            if not found:
                raise ValueError(f"Directory '{item}' contains no FASTA files "
                                 f"({', '.join(FASTA_SUFFIXES)}, optionally .gz)")
            expanded.extend(found)
        else:
            expanded.append(Path(item))
    return expanded


def name_genomes(fastas) -> list[dict]:
    """[{name, fasta}] for each input FASTA; names must be unique and usable as directory names and ID prefixes."""
    genomes, sources = [], {}
    for fasta in fastas:
        name = genome_name(fasta)
        # A leading dot would make genomes/./ or genomes/../; braces would be read
        # as Snakemake wildcards; quotes would need quoting in the combined tables.
        if not name or name.startswith(".") or re.search(r"[\s{}\"]", name):
            raise ValueError(f"Genome name {name!r} from '{fasta}' cannot be used: it must not start with '.' "
                             "or contain whitespace, braces or quotes; rename the file")
        if name in sources:
            raise ValueError(f"Two input FASTAs give the genome name {name!r}: '{sources[name]}' and '{fasta}'")
        sources[name] = fasta
        genomes.append({"name": name, "fasta": str(fasta)})
    return genomes


def prefixed_id(genome: str, gene_id: str) -> str:
    return f"{genome}{GENE_ID_SEPARATOR}{gene_id}"


def check_combined_ids(genome_gene_ids: dict[str, list[str]]) -> None:
    """Fail if prefixing makes two genes share an ID (e.g. genome 'a__b' gene 'c' and genome 'a' gene 'b__c')."""
    seen = {}
    for genome, gene_ids in genome_gene_ids.items():
        for gene in gene_ids:
            combined = prefixed_id(genome, gene)
            if combined in seen:
                raise ValueError(f"Gene {gene!r} of genome {genome!r} and gene {seen[combined][1]!r} of genome "
                                 f"{seen[combined][0]!r} both become {combined!r}; rename a genome")
            seen[combined] = (genome, gene)


def _lines(path):
    """The TSV's records, each with its line ending, split only at a "\n" outside quotes.

    str.splitlines would also split at form feeds and Unicode line separators,
    which polars and the csv module leave unquoted in free-text columns, and a
    quoted field may itself hold a newline.
    """
    with open(path, encoding="utf-8", newline="") as handle:
        text = handle.read()
    records, current = [], ""
    pieces = text.split("\n")
    for index, piece in enumerate(pieces):
        last = index == len(pieces) - 1
        current += piece if last else piece + "\n"
        # Writers quote every field holding a quote character and double the
        # quotes inside it, so an odd count means the record continues.
        if not last and current.count('"') % 2:
            continue
        if current:
            records.append(current)
        current = ""
    return records


def _first_field(line: str) -> tuple[str, str]:
    """(gene ID, raw rest of the line) of a TSV record whose first column is gene_id."""
    raw, tab, rest = line.partition("\t")
    if not tab:
        raw, rest = line.rstrip("\r\n"), line[len(line.rstrip("\r\n")):]
    gene = next(csv.reader([raw], delimiter="\t"))[0] if raw.startswith('"') else raw
    return gene, (tab + rest) if tab else rest


def _quoted(value: str) -> str:
    """A field as the csv module (and polars' `quote_style="necessary"`) writes it."""
    if any(char in value for char in '"\t\r\n'):
        return '"' + value.replace('"', '""') + '"'
    return value


def combine_gene_table(sources, output) -> list[dict]:
    """Concatenate per-genome tables whose first column is gene_id.

    `sources` is [(genome, path)]. Gene IDs are prefixed with `<genome>__` and
    `genome` and `source_gene_id` columns are inserted immediately after
    `gene_id`; all remaining columns are copied byte for byte in genome then
    row order. Returns the gene-genome map rows.
    """
    header, rows, seen = None, [], {}
    with open(output, "w", encoding="utf-8", newline="") as out:
        for genome, path in sources:
            lines = _lines(path)
            if not lines:
                raise ValueError(f"{path} is empty")
            if header is None:
                header = lines[0]
                if not header.startswith("gene_id\t") and header.rstrip("\r\n") != "gene_id":
                    raise ValueError(f"{path} does not start with a gene_id column")
                _, header_rest = _first_field(header)
                out.write("gene_id\tgenome\tsource_gene_id" + header_rest)
            elif lines[0] != header:
                raise ValueError(f"{path} has different columns from the first genome's table")
            for line in lines[1:]:
                if not line.strip("\r\n"):
                    raise ValueError(f"{path} has a blank line")
                if not line.endswith("\n"):
                    line += "\n"  # the next genome's rows follow
                gene, rest = _first_field(line)
                combined = prefixed_id(genome, gene)
                if combined in seen and seen[combined] != genome:
                    raise ValueError(f"Genes of genomes {seen[combined]!r} and {genome!r} both become "
                                     f"{combined!r}; rename a genome")
                seen[combined] = genome
                rows.append({"gene_id": combined, "genome": genome, "source_gene_id": gene})
                out.write(f"{_quoted(combined)}\t{_quoted(genome)}\t{_quoted(gene)}{rest}")
    return rows


def combine_genome_table(paths, output) -> None:
    """Concatenate per-genome tables with the same header (the first genome's), in genome order."""
    header = None
    with open(output, "w", encoding="utf-8", newline="") as out:
        for path in paths:
            lines = _lines(path)
            if not lines:
                raise ValueError(f"{path} is empty")
            if header is None:
                header = lines[0]
                out.write(header)
            elif lines[0] != header:
                raise ValueError(f"{path} has different columns from the first genome's table")
            out.writelines(line if line.endswith("\n") else line + "\n" for line in lines[1:])


def combine_specialisation_metadata(sources, combined_annotations, output, *, combined_markers=None) -> None:
    """Write combined specialisation metadata pointing at the combined run tables."""
    combined_annotations = Path(combined_annotations).resolve()
    base = json.loads(Path(sources[0]).read_text(encoding="utf-8"))
    base["genome_id"] = None
    base["genome_column"] = "genome"
    inputs = dict(base.get("inputs") or {})
    inputs["annotations"] = {
        "path": str(combined_annotations),
        "sha256": hashlib.sha256(combined_annotations.read_bytes()).hexdigest(),
    }
    if combined_markers is not None and Path(combined_markers).is_file():
        combined_markers = Path(combined_markers).resolve()
        inputs["markers"] = {
            "path": str(combined_markers),
            "sha256": hashlib.sha256(combined_markers.read_bytes()).hexdigest(),
        }
    base["inputs"] = inputs
    Path(output).write_text(json.dumps(base, indent=2) + "\n", encoding="utf-8")


def combine_genomes(genome_names, run_dirs, output_dir, tables, *, organized=False) -> None:
    """Write the combined tables from finished per-genome runs.

    `tables` are file names present in every run directory. Combined gene tables
    embed `genome` and `source_gene_id` columns directly.
    """
    for name in tables:
        sources = [
            Path(run_dir) / name if (Path(run_dir) / name).is_file()
            else (read_path(run_dir, name) if organized else output_path(run_dir, name, organized=False))
            for run_dir in run_dirs
        ]
        destination = output_path(output_dir, name, organized=organized)
        destination.parent.mkdir(parents=True, exist_ok=True)
        if name in GENE_TABLES or name == MARKERS_TABLE:
            combine_gene_table(list(zip(genome_names, sources)), destination)
        elif name == "kolach_specialisation_metadata.json":
            combined_markers = output_path(output_dir, MARKERS_TABLE, organized=organized)
            combine_specialisation_metadata(sources, output_path(output_dir, ANNOTATIONS, organized=organized),
                                            destination, combined_markers=combined_markers)
        else:
            combine_genome_table(sources, destination)
