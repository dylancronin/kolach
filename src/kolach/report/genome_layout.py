"""Gene positions on contigs for the report's circular genome plot.

Positions come from a GFF3 of the genes (Prodigal's own output, which
`kolach annotate --genome-fasta` writes as `genes/genes.gff` or `genes/<genome>.gff`, or another
caller's such as DRAM's `genes.gff`). A gene is matched to the run's gene IDs by
its `ID` attribute or, for Prodigal's native `ID=<n>_<k>`, by `<contig>_<k>` (the
protein name Prodigal writes); in a multi-genome run either may carry the
`<genome>__` prefix of the combined tables. Contig lengths come from contig
FASTA files when given (which also give GC content), else from the GFF's
`##sequence-region` or Prodigal `# Sequence Data:` lines, else the last gene end.
"""

from collections import defaultdict
import gzip
from pathlib import Path
import re

from kolach.run.genomes import COMPRESSED_SUFFIXES, GENE_ID_SEPARATOR, genome_name
from kolach.run.layout import GENES_DIR, read_path

PRODIGAL_GFF = "prodigal_genes.gff"
PRODIGAL_ID = re.compile(r"\d+_(\d+)")
# Windows per genome for the gene density and GC rings.
WINDOWS = 720


def _open(path):
    path = Path(path)
    return gzip.open(path, "rt", encoding="utf-8") if path.suffix in (".gz", ".gzip") else open(path, encoding="utf-8")


def read_gff(path) -> tuple[dict, list]:
    """(contig -> length from the header lines, [(contig, start, end, strand, ids)]) of a GFF's CDS."""
    lengths, genes = {}, []
    with _open(path) as handle:
        for line in handle:
            if line.startswith("##FASTA"):
                break
            if line.startswith("##sequence-region"):
                parts = line.split()
                if len(parts) >= 4 and parts[3].isdigit():
                    lengths[parts[1]] = int(parts[3])
                continue
            if line.startswith("# Sequence Data:"):
                fields = dict(item.split("=", 1) for item in line.split(":", 1)[1].strip().split(";") if "=" in item)
                name = fields.get("seqhdr", "").strip().strip('"').split()
                if name and fields.get("seqlen", "").isdigit():
                    lengths[name[0]] = int(fields["seqlen"])
                continue
            if line.startswith("#") or not line.strip():
                continue
            cells = line.rstrip("\n").split("\t")
            if len(cells) < 9 or cells[2] != "CDS" or not (cells[3].isdigit() and cells[4].isdigit()):
                continue
            attributes = dict(item.split("=", 1) for item in cells[8].split(";") if "=" in item)
            gene = attributes.get("ID", "").strip()
            ids = [gene] if gene else []
            native = PRODIGAL_ID.fullmatch(gene) if cells[1].lower().startswith("prodigal") else None
            if native:
                # Prodigal names its proteins <contig>_<n>; the raw <seqnum>_<n> can name another contig.
                ids.insert(0, f"{cells[0]}_{native.group(1)}")
            genes.append((cells[0], int(cells[3]), int(cells[4]), -1 if cells[6] == "-" else 1, ids))
    return lengths, genes


def read_fasta_contigs(path) -> dict[str, tuple[int, int, int]]:
    """contig -> (length, G+C count, A/C/G/T count) of a nucleotide FASTA, by first header token."""
    contigs, name, counts = {}, None, [0, 0, 0]
    with _open(path) as handle:
        for line in handle:
            if line.startswith(">"):
                if name is not None:
                    contigs[name] = tuple(counts)
                name, counts = (line[1:].split() or [""])[0], [0, 0, 0]
                if name in contigs:
                    raise ValueError(f"Duplicate contig ID {name!r} in {path}")
            elif name is not None:
                sequence = line.strip().upper()
                gc = sequence.count("G") + sequence.count("C")
                counts[0] += len(sequence)
                counts[1] += gc
                counts[2] += gc + sequence.count("A") + sequence.count("T")
    if name is not None:
        contigs[name] = tuple(counts)
    return contigs


def _gc_windows(path, contigs: set, window: int) -> dict[str, list]:
    """GC fraction of A/C/G/T bases per window of each named contig (None for a window of only N)."""
    sequences, name, chunks = {}, None, []
    with _open(path) as handle:
        for line in handle:
            if line.startswith(">"):
                if name in contigs:
                    sequences[name] = "".join(chunks).upper()
                name, chunks = (line[1:].split() or [""])[0], []
            elif name in contigs:
                chunks.append(line.strip())
    if name in contigs:
        sequences[name] = "".join(chunks).upper()
    result = {}
    for name, sequence in sequences.items():
        values = []
        for start in range(0, len(sequence), window):
            piece = sequence[start:start + window]
            gc = piece.count("G") + piece.count("C")
            acgt = gc + piece.count("A") + piece.count("T")
            values.append(round(gc / acgt, 4) if acgt else None)
        result[name] = values
    return result


def default_gffs(input_dir: Path, source_names=None) -> list[tuple[Path, str]]:
    """The run's own Prodigal GFFs: (path, gene ID prefix)."""
    root = read_path(input_dir, PRODIGAL_GFF)
    gffs = sorted((input_dir / GENES_DIR).glob("*.gff"))
    if source_names is not None and len(source_names) > 1:
        return [(gff, gff.stem + GENE_ID_SEPARATOR) for gff in gffs if gff.stem in source_names]
    if source_names is not None and len(source_names) == 1:
        return [(root, "")] if root.is_file() else []
    if gffs == [root]:
        return [(root, "")]
    return [(gff, gff.stem + GENE_ID_SEPARATOR) for gff in gffs]


def _source_owner(path, stem, owners, matches):
    """Resolve a source by its name, then by an owner common to its matched records."""
    hint = None
    if stem is not None:
        hint = next((name for name in (stem, *(p.name for p in path.absolute().parents)) if name in owners), None)
    common = None
    for candidates in matches:
        if not candidates:
            continue
        if hint and hint not in candidates:
            raise ValueError(f"{path} names genome {hint!r} but contains records matching "
                             f"{', '.join(sorted(candidates))}. Give a pooled file a distinct name.")
        common = set(candidates) if common is None else common.intersection(candidates)
    return hint or (next(iter(common)) if common and len(common) == 1 else None)


def _gff_stem(path):
    if path.suffix.lower() in COMPRESSED_SUFFIXES:
        path = path.with_suffix("")
    return path.stem


def _gene_matches(ids, genome_of, raw_genes):
    """One candidate gene per genome, respecting the GFF's ID preference order."""
    matches = {}
    for raw in ids:
        if raw in genome_of:
            matches.setdefault(genome_of[raw], raw)
        for owner, gene in raw_genes.get(raw, {}).items():
            matches.setdefault(owner, gene)
    return matches


def _gff_matches(genes, genome_of, raw_genes, prefix=""):
    # A Prodigal raw ID can equal another CDS's protein name. Give every CDS
    # its chance to match the preferred protein name before using raw IDs.
    matches = [_gene_matches([prefix + raw for raw in ids[:1]], genome_of, raw_genes)
               for *_, ids in genes]
    preferred = {gene for candidates in matches for gene in candidates.values()}
    for (*_, ids), candidates in zip(genes, matches):
        for name, gene in _gene_matches([prefix + raw for raw in ids[1:]], genome_of, raw_genes).items():
            if gene not in preferred:
                candidates.setdefault(name, gene)
    return matches


def _one_owner(path, record, candidates):
    if len(candidates) > 1:
        raise ValueError(f"Ambiguous genome for {record!r} in {path}: {', '.join(sorted(candidates))}. "
                         "Use files named for their genomes or place them in genome-named directories.")
    return next(iter(candidates), None)


def genome_layout(input_dir, genome_of: dict, genome_names: list, wanted: set, gffs=None, contigs=None,
                  *, source_names=None) -> dict:
    """Per genome: contigs, gene density and GC windows, and positions of the `wanted` genes.

    `genome_of` maps every annotated gene to its genome. `gffs` and `contigs`
    are explicit files; without `gffs`, the run's own Prodigal GFFs are used.
    Contigs are kept per genome, because genomes of one run can share contig
    names (k141_1, NODE_1...). Genomes without any placed gene are left out.
    """
    input_dir = Path(input_dir)
    sources = [(Path(path), None) for path in gffs] if gffs else default_gffs(input_dir, source_names)
    if not sources:
        return {}
    owners = set(genome_of.values())
    raw_genes = defaultdict(dict)
    for gene, owner in genome_of.items():
        prefix = owner + GENE_ID_SEPARATOR
        if gene.startswith(prefix):
            raw_genes[gene[len(prefix):]][owner] = gene

    # Resolve ownership against the whole run before limiting the displayed genomes.
    header_lengths, contig_genes, placed, gene_sources = {}, defaultdict(list), {}, {}
    original_contigs = {}
    for path, prefix in sources:
        lengths, genes = read_gff(path)
        if prefix is None:
            matches = _gff_matches(genes, genome_of, raw_genes)
            owner = _source_owner(path, _gff_stem(path), owners, matches)
        else:
            matches = _gff_matches(genes, genome_of, {}, prefix)
            owner = _source_owner(path, None, owners, matches)
        contig_owners = defaultdict(set)
        for (contig, start, end, strand, ids), candidates in zip(genes, matches):
            gene_owner = owner or _one_owner(path, ids[0] if ids else contig, candidates)
            gene = candidates.get(gene_owner)
            if gene is None:
                continue
            contig_owners[contig].add(gene_owner)
            key = (gene_owner, contig)
            position = (key, start, end, strand)
            if gene in placed:
                if path != gene_sources[gene] and position != placed[gene]:
                    raise ValueError(f"Conflicting positions for gene {gene!r} in {gene_sources[gene]} and {path}.")
                continue
            placed[gene] = position
            gene_sources[gene] = path
            contig_genes[key].append(gene)
        for contig in contig_owners.keys() | lengths.keys():
            for name in (owner,) if owner else contig_owners[contig]:
                key = (name, contig)
                if prefix and original_contigs.setdefault(key, prefix) != prefix:
                    raise ValueError(f"Contig {contig!r} occurs in multiple source genomes assigned to {name!r}.")
                if contig in lengths and header_lengths.setdefault(key, lengths[contig]) != lengths[contig]:
                    raise ValueError(f"Conflicting GFF lengths for contig {contig!r} of genome {name!r} in {path}.")

    owners_by_contig = defaultdict(set)
    for genome, contig in contig_genes.keys() | header_lengths.keys():
        owners_by_contig[contig].add(genome)
    fasta = {}
    for item in contigs or []:
        path = Path(item)
        records = {name: counts for name, counts in read_fasta_contigs(path).items() if name and counts[0] > 0}
        owner = _source_owner(path, genome_name(path), owners, (owners_by_contig[name] for name in records))
        for name, counts in records.items():
            genome = owner or _one_owner(path, name, owners_by_contig[name])
            if genome is None:
                continue
            key = (genome, name)
            if key in fasta and fasta[key][1].resolve() != path.resolve():
                raise ValueError(f"Contig {name!r} of genome {genome!r} occurs in both {fasta[key][1]} and {path}.")
            fasta[key] = (counts, path)

    layout = {}
    for genome in genome_names:
        keys = [key for key in contig_genes.keys() | header_lengths.keys() | fasta.keys() if key[0] == genome]
        if not any(key in contig_genes for key in keys):
            continue
        size = {}
        for key in keys:
            ends = [placed[gene][2] for gene in contig_genes.get(key, [])]
            size[key] = fasta[key][0][0] if key in fasta else max(header_lengths.get(key, 0), max(ends, default=0))
        keys = sorted((key for key in keys if size[key] > 0), key=lambda key: (-size[key], key[1]))
        total = sum(size[key] for key in keys)
        window = max(1000, -(-total // WINDOWS))
        index = {key: i for i, key in enumerate(keys)}
        density = [[0] * max(1, -(-size[key] // window)) for key in keys]
        genes, clipped = {}, 0
        for key in keys:
            for gene in contig_genes.get(key, []):
                _, start, end, strand = placed[gene]
                if end > size[key] or start < 1:
                    # A gene past the contig's end (a FASTA that does not match the GFF): keep it on the contig.
                    clipped += 1
                    start, end = min(max(1, start), size[key]), min(max(1, end), size[key])
                bins = density[index[key]]
                bins[min(len(bins) - 1, (start + end) // 2 // window)] += 1
                if gene in wanted:
                    genes[gene] = [index[key], start, end, strand]
        gc = gc_mean = None
        if keys and all(key in fasta for key in keys):
            windows = {}
            for path in {fasta[key][1] for key in keys}:
                names = {key[1] for key in keys if fasta[key][1] == path}
                windows.update({(genome, name): values for name, values in _gc_windows(path, names, window).items()})
            gc = [windows.get(key, []) for key in keys]
            acgt = sum(fasta[key][0][2] for key in keys)
            gc_mean = round(sum(fasta[key][0][1] for key in keys) / acgt, 4) if acgt else None
            if gc_mean is None:
                gc = None
        layout[genome] = {
            "contigs": [[key[1], size[key], len(contig_genes.get(key, []))] for key in keys],
            "win": window, "dens": density, "gc": gc, "gc_mean": gc_mean, "genes": genes, "clipped": clipped,
            "unplaced": sum(1 for gene, owner in genome_of.items() if owner == genome and gene not in placed),
        }
    return layout
