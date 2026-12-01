"""KOfam search and annotation following anvi'o v9's default KO decision rules.

Reference: merenlab/anvio, tag v9, anvio/metabolism/annotate.py.
This implementation operates on protein FASTA files, without a contigs database.
"""
import gzip
import hashlib
import json
import math
from pathlib import Path
import shutil
import tarfile
import tempfile
from urllib.request import urlopen

import polars as pl

from kolach.utils.tables import parse_distinct, raise_first_problem, read_table, require_columns, write_records

REFERENCE = "https://github.com/merenlab/anvio/blob/v9/anvio/metabolism/annotate.py"
BASE_URL = "https://www.genome.jp/ftp/db/kofam/"
FIELDS = ["gene_id", "ko", "assignment", "score_type", "threshold", "bit_score",
          "e_value", "domain_bit_score", "domain_e_value", "definition"]


def read_profiles(path):
    """{KO: ko_list row, with a float threshold}; KOs without a threshold ('-') are left out."""
    if Path(path).stat().st_size == 0:
        raise ValueError("No KOfam profiles with numeric thresholds found")
    table = read_table(path, encoding="utf-8")
    profiles = {}
    if not table.is_empty():
        require_columns(table, ["threshold", "score_type"])
        # anvi'o's default excludes KOs without thresholds.
        table = table.filter(pl.col("threshold") != "-")
        thresholds, errors = parse_distinct(table["threshold"], float)
        finite = [value for value, number in thresholds.items() if math.isfinite(number)]
        raise_first_problem([
            (table["threshold"].is_in(list(errors)), lambda row: str(errors[table["threshold"][row]])),
            (~table["threshold"].is_in(finite) | ~table["score_type"].is_in(["full", "domain"]),
             lambda row: f"Invalid threshold/score type for {table['knum'][row]}"),
        ])
        for row in table.to_dicts():
            profiles[row["knum"]] = {**row, "threshold": thresholds[row["threshold"]]}
    if not profiles:
        raise ValueError("No KOfam profiles with numeric thresholds found")
    return profiles


def download_kofam(directory):
    """Download, validate and combine threshold-bearing profiles; retain checksums."""
    directory = Path(directory)
    directory.mkdir(parents=True, exist_ok=True)
    with tempfile.TemporaryDirectory(dir=directory) as tmp:
        tmp = Path(tmp)
        manifest = {"method_reference": REFERENCE, "downloads": {}}
        for name in ("ko_list.gz", "profiles.tar.gz"):
            digest = hashlib.sha256()
            with urlopen(BASE_URL + name, timeout=120) as response, open(tmp / name, "wb") as out:
                while block := response.read(1024 * 1024):
                    out.write(block)
                    digest.update(block)
            manifest["downloads"][name] = {"url": BASE_URL + name, "sha256": digest.hexdigest()}
        with gzip.open(tmp / "ko_list.gz", "rb") as source, open(tmp / "ko_list", "wb") as out:
            shutil.copyfileobj(source, out)
        profiles = read_profiles(tmp / "ko_list")
        found = set()
        with tarfile.open(tmp / "profiles.tar.gz", "r:gz") as archive, open(tmp / "profiles.hmm", "wb") as out:
            # Stream regular files only; do not extract archive paths or links.
            for member in archive:
                ko = Path(member.name).stem
                if member.isfile() and member.name.endswith(".hmm") and ko in profiles:
                    if ko in found:
                        raise ValueError(f"Duplicate profile: {ko}")
                    with archive.extractfile(member) as source:
                        shutil.copyfileobj(source, out)
                    found.add(ko)
        if found != set(profiles):
            raise ValueError(f"Missing {len(set(profiles) - found)} KOfam profiles")
        (tmp / "manifest.json").write_text(json.dumps(manifest, indent=2) + "\n")
        for name in ("ko_list", "profiles.hmm", "manifest.json"):
            (tmp / name).replace(directory / name)


def count_proteins(path):
    ids = set()
    has_sequence = False
    with open(path, encoding="utf-8") as handle:
        for line in handle:
            line = line.strip()
            if not line:
                continue
            if line.startswith(">"):
                if ids and not has_sequence:
                    raise ValueError("FASTA contains an empty protein sequence")
                header = line[1:].split()
                if not header or header[0] in ids:
                    raise ValueError("FASTA headers must have unique, nonempty IDs")
                ids.add(header[0])
                has_sequence = False
            else:
                if not ids:
                    raise ValueError("FASTA sequence appears before its header")
                has_sequence = True
    if not ids or not has_sequence:
        raise ValueError("FASTA contains no proteins or an empty final sequence")
    return len(ids)


def parse_hits(path):
    with open(path, encoding="utf-8") as handle:
        for line in handle:
            if not line.strip() or line.startswith("#"):
                continue
            cols = line.split(maxsplit=18)
            if len(cols) < 18:
                raise ValueError("Malformed hmmsearch --tblout row")
            yield {"gene_id": cols[0], "ko": cols[2],
                   "e_value": float(cols[4]), "bit_score": float(cols[5]),
                   "domain_e_value": float(cols[7]), "domain_bit_score": float(cols[8])}


def assign_hits(hits, profiles, *, fraction=0.75, evalue=1e-5, rescue=True):
    """Apply initial >= thresholds, then unique-KO rescue with strict > scores."""
    fraction = float(fraction)
    evalue = float(evalue)
    rescue = bool(rescue)
    if not math.isfinite(fraction) or not 0 <= fraction <= 1:
        raise ValueError("Heuristic bit-score fraction must be between 0 and 1")
    if not math.isfinite(evalue) or evalue < 0:
        raise ValueError("Heuristic E-value must be finite and nonnegative")
    accepted, candidates, annotated = [], {}, set()
    for hit in hits:
        profile = profiles[hit["ko"]]
        domain = profile["score_type"] == "domain"
        score = hit["domain_bit_score" if domain else "bit_score"]
        ev = hit["domain_e_value" if domain else "e_value"]
        row = {**hit, "score_type": profile["score_type"],
               "threshold": profile["threshold"], "definition": profile.get("definition", "")}
        if score >= profile["threshold"]:
            accepted.append({**row, "assignment": "threshold"})
            annotated.add(hit["gene_id"])
        elif rescue and ev <= evalue and score > fraction * profile["threshold"]:
            gene = hit["gene_id"]
            if gene not in candidates:
                candidates[gene] = [set(), float("inf"), None]
            candidate = candidates[gene]
            candidate[0].add(hit["ko"])
            if ev <= candidate[1]:
                candidate[1:] = [ev, row]
    for gene, (kos, _, row) in candidates.items():
        if gene not in annotated and len(kos) == 1:
            accepted.append({**row, "assignment": "rescued"})
    return sorted(accepted, key=lambda row: (row["gene_id"], row["ko"]))


def check_dependencies():
    """Fail fast when pyhmmer (HMMER's Python bindings) is unavailable."""
    try:
        import pyhmmer  # noqa: F401
    except ImportError as exc:
        raise ImportError(
            "The KOfam search needs pyhmmer (HMMER 3.4 Python bindings). "
            "Install it with `pip install pyhmmer` or activate the kolach environment."
        ) from exc


def _name(value):
    return value.decode() if isinstance(value, bytes) else value


def _tblout(value, spec):
    """A value as `hmmsearch --tblout` prints it, parsed back."""
    return float(format(value, spec))


def search_hits(hmm_path, fasta, count, threads=1, no_prefiltering=False):
    """hmmsearch the KOfam profiles against the proteins with pyhmmer; yield tblout-style hits.

    pyhmmer loads the proteins once and hands profiles to worker threads as it
    reads them, so each profile is read and prepared once. (One `hmmsearch
    --cpu N` keeps only ~3 cores busy on a genome, and anvi'o's split of the
    proteins across processes makes every process read all profiles again.)
    Hits come in profile-file order, best first within a profile, as in the
    tblout. Values are rounded as the tblout prints them (E-values %.2g, scores
    %.1f) because the KOfam thresholds were validated against those values;
    full precision could flip a hit that sits on a threshold.
    """
    import pyhmmer
    from pyhmmer.easel import Alphabet, SequenceFile
    from pyhmmer.plan7 import HMMFile

    amino = Alphabet.amino()
    with SequenceFile(str(fasta), format="fasta", digital=True, alphabet=amino) as handle:
        sequences = handle.read_block()
    options = {"cpus": threads, "Z": count, "domZ": count}
    if no_prefiltering:
        options.update(T=-20, domT=-20)  # hmmsearch -T -20 --domT -20
    with HMMFile(str(hmm_path)) as hmms:
        for hits in pyhmmer.hmmsearch(hmms, sequences, **options):
            ko = _name(hits.query.name)
            for hit in hits.reported:
                best = hit.best_domain
                yield {"gene_id": _name(hit.name), "ko": ko,
                       "e_value": _tblout(hit.evalue, ".2g"), "bit_score": _tblout(hit.score, ".1f"),
                       # The tblout's best-domain E-value is that domain's P-value times Z.
                       "domain_e_value": _tblout(best.pvalue * count, ".2g"),
                       "domain_bit_score": _tblout(best.score, ".1f")}


def annotate(args, output):
    check_dependencies()
    db = Path(args.database_dir).expanduser().resolve() / "kofam"
    profiles = read_profiles(db / "ko_list")
    fasta = Path(args.protein_fasta).expanduser().resolve()
    count = count_proteins(fasta)
    threads = getattr(args, "threads", 1)
    if threads < 1:
        raise ValueError("Threads must be at least 1")
    # Z/domZ fixed to the protein count, as anvi'o passes -Z/--domZ.
    hits = search_hits(db / "profiles.hmm", fasta, count, threads=threads,
                       no_prefiltering=getattr(args, "no_hmmer_prefiltering", False))
    rows = assign_hits(hits, profiles,
                       fraction=getattr(args, "heuristic_bitscore_fraction", 0.75),
                       evalue=getattr(args, "heuristic_e_value", 1e-5),
                       rescue=not getattr(args, "skip_bitscore_heuristic", False))
    # csv.DictWriter's default CRLF line endings, kept for byte-identical tables.
    write_records(rows, output, FIELDS, lineterminator="\r\n")
