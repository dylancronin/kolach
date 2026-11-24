"""Functional enrichment across groups of genomes (`kolach compare`).

A Python port of anvi'o's `anvi-compute-functional-enrichment-across-genomes`
(Shaiber, Willis et al. 2020, https://doi.org/10.1186/s13059-020-02195-w). For
each feature (KO, KEGG pathway, CAZy family or specialisation pathway), the
number of genomes in each group that carry it is tested with the Rao score test
of a binomial GLM, `cbind(x, N - x) ~ group`, against the intercept-only model.
With one categorical predictor this score statistic is Pearson's chi-square on
the group x (present, absent) table, with (groups - 1) degrees of freedom.
p-values are converted to Storey q-values with the procedure in anvi'o's
`anvi-script-enrichment-stats`, ported from R qvalue 2.34.0 (`pi0est` with
`pi0.method="smoother"` and `smooth.df=3`, then `qvalue`).
"""

import csv
import hashlib
import json
import math
import re
from pathlib import Path

import numpy as np
from scipy.optimize import brentq
from scipy.stats import chi2

from kolach import package_version
from kolach.metabolism.evaluate import read_tsv
from kolach.metabolism.specialise import parse_bool, parse_kos

FEATURE_TYPES = ("ko", "pathway", "cazy", "specialisation")
UNGROUPED = "UNGROUPED"
CITATION = ("Shaiber, Willis et al. (2020) Functional and genetic markers of niche partitioning among "
            "enigmatic members of the human oral microbiome. Genome Biology 21:292. "
            "https://doi.org/10.1186/s13059-020-02195-w")
PATHWAY_NODE = re.compile(r"^(\d{5})\s+(.*?)\s*\[PATH:ko\d{5}\]\s*$")


# ---------------------------------------------------------------------------
# Statistics
# ---------------------------------------------------------------------------

def rao_score_test(present, totals) -> tuple[float, float]:
    """Rao score statistic and p-value for presence counts across groups.

    `present[g]` genomes of `totals[g]` carry the feature. A feature present in
    all or none of the genomes has no variation to test: score 0, p-value 1.
    """
    x = np.asarray(present, dtype=float)
    n = np.asarray(totals, dtype=float)
    if len(x) != len(n) or len(n) < 2 or np.any(n <= 0) or np.any(x < 0) or np.any(x > n):
        raise ValueError("Presence counts must lie within positive group sizes for at least two groups")
    pooled = x.sum() / n.sum()
    if pooled <= 0 or pooled >= 1:
        return 0.0, 1.0
    expected = n * pooled
    statistic = float(np.sum((x - expected) ** 2 / (expected * (1 - pooled))))
    return statistic, float(chi2.sf(statistic, len(n) - 1))


def r_seq(start: float, stop: float, step: float) -> list[float]:
    """R's `seq(start, stop, step)` for increasing sequences, including its final `pmin(x, stop)`.

    The clamp matters: 0.05 + 18 * 0.05 is 0.9500000000000001, and R's 0.95 keeps
    p-values equal to 0.95 in pi0(0.95).
    """
    count = math.floor((stop - start) / step + 1e-10)
    return [min(start + i * step, stop) for i in range(count + 1)]


def smoothing_spline_df(x, y, df: float = 3.0) -> np.ndarray:
    """Fitted values of the natural cubic smoothing spline with `df` effective degrees of freedom.

    Minimises sum((y - f)^2) + lam * integral(f''^2), with lam chosen so that the
    trace of the smoother matrix equals `df` (Green & Silverman's Reinsch form).
    R's `smooth.spline(x, y, df=df)` fits the same spline (all knots below 50
    points) but finds its smoothing parameter by an approximate search, so the
    two agree to a small tolerance rather than exactly.
    """
    x = np.asarray(x, dtype=float)
    y = np.asarray(y, dtype=float)
    n = len(x)
    if n < 3 or len(np.unique(x)) != n or not np.all(np.diff(x) > 0):
        raise ValueError("Smoothing needs at least three increasing x values")
    if not 2 < df < n:
        raise ValueError(f"Spline degrees of freedom must be within (2, {n})")
    h = np.diff(x)
    q = np.zeros((n, n - 2))
    r = np.zeros((n - 2, n - 2))
    for j in range(1, n - 1):
        q[j - 1, j - 1] = 1 / h[j - 1]
        q[j, j - 1] = -1 / h[j - 1] - 1 / h[j]
        q[j + 1, j - 1] = 1 / h[j]
        r[j - 1, j - 1] = (h[j - 1] + h[j]) / 3
        if j < n - 2:
            r[j - 1, j] = r[j, j - 1] = h[j] / 6
    penalty = q @ np.linalg.solve(r, q.T)
    eigenvalues, vectors = np.linalg.eigh((penalty + penalty.T) / 2)
    eigenvalues = np.clip(eigenvalues, 0, None)

    def excess(log_lam):
        return float(np.sum(1 / (1 + math.exp(log_lam) * eigenvalues)) - df)

    log_lam = brentq(excess, -60, 60, xtol=1e-12)
    shrink = 1 / (1 + math.exp(log_lam) * eigenvalues)
    return vectors @ (shrink * (vectors.T @ y))


def pi0_estimate(pvalues, lambdas) -> float:
    """Port of qvalue::pi0est(pi0.method="smoother", smooth.df=3, smooth.log.pi0=FALSE)."""
    p = np.asarray(pvalues, dtype=float)
    lambdas = sorted(lambdas)
    if len(p) == 0 or p.min() < 0 or p.max() > 1:
        raise ValueError("p-values not in valid range [0, 1]")
    if 1 < len(lambdas) < 4:
        raise ValueError(f"length(lambda)={len(lambdas)}; smoothing needs at least 4 lambda values")
    if min(lambdas) < 0 or max(lambdas) >= 1:
        raise ValueError("Lambda must be within [0, 1)")
    if len(lambdas) == 1:
        pi0 = min(float(np.mean(p >= lambdas[0])) / (1 - lambdas[0]), 1.0)
    else:
        # R counts with tabulate(findInterval(p, lambda)), which is shorter than lambda
        # when no p-value reaches the largest lambda; the missing counts are NA and
        # smooth.spline fails. This only happens with a user --qlambda above max(p).
        if p.max() < lambdas[-1]:
            raise ValueError("No p-value reaches the largest lambda")
        raw = [float(np.mean(p >= value)) / (1 - value) for value in lambdas]
        pi0 = min(float(smoothing_spline_df(lambdas, raw, df=3)[-1]), 1.0)
    if pi0 <= 0:
        raise ValueError("The estimated pi0 <= 0")
    return pi0


def storey_qvalues(pvalues, qlambda=None) -> dict:
    """q-values as computed by anvi'o's `anvi-script-enrichment-stats`.

    Lambdas run from 0.05 to `qlambda` (default min(0.95, max p)) in steps of
    0.05. If pi0 cannot be estimated, lambda 0.2 alone is tried; if that also
    fails, q-values are missing (None), as in anvi'o.
    """
    p = np.asarray(pvalues, dtype=float)
    max_lambda = float(qlambda) if qlambda is not None else min(0.95, float(p.max()))
    if max_lambda < 0.05:
        raise ValueError(f"The maximum lambda for q-value estimation is {max_lambda:g} (< 0.05) because all "
                         "p-values are small; set --qlambda to a value >= 0.05")
    lambdas = r_seq(0.05, max_lambda, 0.05)
    note = "smoother" if len(lambdas) > 1 else "single_lambda"
    try:
        pi0 = pi0_estimate(p, lambdas)
    except (ValueError, np.linalg.LinAlgError):
        lambdas, note = [0.2], "fallback_lambda_0.2"
        try:
            pi0 = pi0_estimate(p, lambdas)
        except ValueError:
            return {"qvalues": None, "pi0": None, "lambdas": lambdas, "method": "unavailable"}
    m = len(p)
    order = np.argsort(-p, kind="stable")
    ranks = np.arange(m, 0, -1)
    adjusted = np.minimum(1, np.minimum.accumulate(p[order] * m / ranks))
    q = np.empty(m)
    q[order] = pi0 * adjusted
    return {"qvalues": q.tolist(), "pi0": pi0, "lambdas": lambdas, "method": note}


# ---------------------------------------------------------------------------
# Inputs
# ---------------------------------------------------------------------------

def read_groups(path) -> dict[str, str]:
    """genome -> group from an anvi'o groups-txt: genomes in the first column (any header) and a `group` column."""
    columns, rows = read_tsv(path)
    if "group" not in columns or len(columns) < 2 or columns[0] == "group":
        raise ValueError(f"Groups file {path} needs genome names in its first column and a 'group' column")
    name_column = columns[0]
    groups = {}
    for row in rows:
        genome, group = row[name_column].strip(), row["group"].strip()
        if not genome or not group:
            raise ValueError(f"Empty genome or group name in {path}")
        if genome in groups:
            raise ValueError(f"Genome {genome!r} is listed more than once in {path}")
        groups[genome] = group
    if not groups:
        raise ValueError(f"No genomes in groups file {path}")
    return groups


def _gene_genomes(columns, rows, gene_genome_map=None, genome_column=None) -> list[str]:
    """The genome of each annotation row (same rules as `specialise.read_annotations`)."""
    if gene_genome_map is not None and genome_column is not None:
        raise ValueError("Choose a gene/genome map or a genome column, not both")
    if "gene_id" not in columns:
        raise ValueError("Annotation table requires a gene_id column")
    if gene_genome_map is not None:
        map_columns, map_rows = read_tsv(gene_genome_map)
        if not {"gene_id", "genome"} <= set(map_columns):
            raise ValueError("Gene/genome map requires gene_id and genome columns")
        mapping = {}
        for row in map_rows:
            gene, genome = row["gene_id"].strip(), row["genome"].strip()
            if not gene or not genome:
                raise ValueError(f"Empty gene ID or genome in gene/genome map {gene_genome_map}")
            if gene in mapping:
                raise ValueError(f"Gene {gene!r} is listed more than once in {gene_genome_map}")
            mapping[gene] = genome
        genomes = [mapping.get(row["gene_id"]) for row in rows]
    else:
        genome_column = genome_column or "genome"
        if genome_column not in columns:
            raise ValueError(f"Annotation table has no {genome_column!r} column; "
                             "give --gene-genome-map or --genome-column")
        genomes = [row[genome_column] for row in rows]
    seen = set()
    for row, genome in zip(rows, genomes):
        if not row["gene_id"] or not genome:
            raise ValueError(f"Missing gene or genome mapping for {row['gene_id']!r}")
        if (genome, row["gene_id"]) in seen:
            raise ValueError(f"Duplicate annotation for {genome}/{row['gene_id']}")
        seen.add((genome, row["gene_id"]))
    return genomes


def kegg_pathways(json_path) -> dict[str, dict[str, str]]:
    """KO -> {pathway id (e.g. ko00010): name} for KEGG pathway maps ([PATH:...]) in ko00001.json."""
    data = json.loads(Path(json_path).read_text(encoding="utf-8"))
    mapping: dict[str, dict[str, str]] = {}

    def walk(node, pathway=None):
        name = node.get("name", "").strip()
        match = PATHWAY_NODE.match(name)
        if match:
            pathway = (f"ko{match.group(1)}", match.group(2))
        parts = name.split(None, 1)
        if pathway and not node.get("children") and parts and re.fullmatch(r"K\d{5}", parts[0]):
            mapping.setdefault(parts[0], {})[pathway[0]] = pathway[1]
        for child in node.get("children", []):
            walk(child, pathway)

    walk(data)
    return mapping


def _hierarchy_path(database_dir) -> Path:
    from kolach.pathways import download_kegg_hierarchy, is_valid_hierarchy_json

    path = Path(database_dir) / "ko00001.json"
    return path if is_valid_hierarchy_json(path) else download_kegg_hierarchy(database_dir)


def read_genome_features(annotation_table, features=("ko",), *, gene_genome_map=None, genome_column=None,
                         ko_column="accepted_ko", database_dir=None, metabolic_pathways=None) -> dict:
    """Features per genome: {feature_type: {genome: {feature_id: description}}}.

    Every genome in the annotation table is present for every feature type, even
    with no features, so that it counts towards its group's size.
    """
    unknown = set(features) - set(FEATURE_TYPES)
    if unknown or not features:
        raise ValueError(f"Unknown feature type(s): {sorted(unknown)}; choose from {list(FEATURE_TYPES)}")
    columns, rows = read_tsv(annotation_table)
    genomes = _gene_genomes(columns, rows, gene_genome_map, genome_column)
    names = list(dict.fromkeys(genomes))
    result = {feature: {genome: {} for genome in names} for feature in features}

    needs_kos = {"ko", "pathway"} & set(features)
    if needs_kos and ko_column not in columns:
        raise ValueError(f"Annotation table has no KO column {ko_column!r}")
    if "cazy" in features and "dbcan_id" not in columns:
        raise ValueError("Annotation table has no dbcan_id column; annotate with dbCAN (--databases ... dbcan)")
    pathway_map = kegg_pathways(_hierarchy_path(database_dir)) if "pathway" in features else {}

    for row, genome in zip(rows, genomes):
        kos = parse_kos(row[ko_column]) if needs_kos else set()
        if ko_column == "accepted_ko" and len(kos) > 1:
            raise ValueError(f"accepted_ko must be a single KO for {row['gene_id']}")
        if "ko" in features:
            definition = row.get("definition", "-") if ko_column == "accepted_ko" else "-"
            for ko in kos:
                current = result["ko"][genome].get(ko, "-")
                result["ko"][genome][ko] = current if current != "-" else (definition or "-")
        if "pathway" in features:
            for ko in kos:
                result["pathway"][genome].update(pathway_map.get(ko, {}))
        if "cazy" in features:
            value = row["dbcan_id"].strip()
            if value not in ("", "-"):
                for family in value.split(";"):
                    if not family.strip():
                        raise ValueError(f"Malformed dbcan_id for {row['gene_id']}: {value!r}")
                    result["cazy"][genome][family.strip()] = "-"

    if "specialisation" in features:
        if metabolic_pathways is None:
            raise ValueError("The specialisation feature needs a kolach_metabolic_pathways.tsv table")
        sp_columns, sp_rows = read_tsv(metabolic_pathways)
        if not {"genome", "pathway", "called"} <= set(sp_columns):
            raise ValueError(f"{metabolic_pathways} needs genome, pathway and called columns")
        assessed = set()
        for row in sp_rows:
            if row["genome"] not in result["specialisation"]:
                continue
            assessed.add(row["genome"])
            if parse_bool(row["called"]):
                result["specialisation"][row["genome"]][row["pathway"]] = "-"
        missing = [genome for genome in names if genome not in assessed]
        if missing:
            raise ValueError(f"{len(missing)} genome(s) have no rows in {metabolic_pathways}, e.g. {missing[0]!r}")
    return result


def assign_groups(genomes, groups: dict[str, str], include_ungrouped=False) -> tuple[dict[str, str], list[str]]:
    """Map annotated genomes to groups; return (genome -> group, ungrouped genomes)."""
    missing = [genome for genome in groups if genome not in genomes]
    if missing:
        raise ValueError(f"{len(missing)} genome(s) in the groups file are not in the annotation table, "
                         f"e.g. {missing[0]!r}")
    ungrouped = [genome for genome in genomes if genome not in groups]
    assigned = {genome: groups[genome] for genome in genomes if genome in groups}
    if include_ungrouped:
        if UNGROUPED in groups.values() and ungrouped:
            raise ValueError(f"Group name {UNGROUPED!r} is reserved for --include-ungrouped")
        assigned.update({genome: UNGROUPED for genome in ungrouped})
    if len(set(assigned.values())) < 2:
        raise ValueError("Enrichment needs at least two groups of genomes")
    return assigned, ungrouped


# ---------------------------------------------------------------------------
# Tables
# ---------------------------------------------------------------------------

def occurrence_rows(genome_features: dict[str, dict[str, str]], assigned: dict[str, str]) -> tuple[list, list]:
    """Per-feature group proportions in anvi'o's layout; returns (group names, rows)."""
    group_names = sorted(set(assigned.values()))
    sizes = {group: sum(1 for g in assigned.values() if g == group) for group in group_names}
    descriptions: dict[str, str] = {}
    counts: dict[str, dict[str, int]] = {}
    # As in anvi'o, a feature found only in genomes without a group still gets a row
    # (present in no group: score 0, p-value 1), and counts towards the q-values.
    for genome, features in genome_features.items():
        group = assigned.get(genome)
        for feature, description in features.items():
            if descriptions.get(feature, "-") == "-":
                descriptions[feature] = description or "-"
            present = counts.setdefault(feature, dict.fromkeys(group_names, 0))
            if group is not None:
                present[group] += 1
    total = sum(sizes.values())
    rows = []
    for feature in sorted(counts):
        present = counts[feature]
        pooled = sum(present.values()) / total
        enriched = [g for g in group_names if present[g] / sizes[g] > pooled]
        row = {"feature": feature, "description": descriptions[feature],
               "associated_groups": ",".join(enriched) or "-", "_present": present, "_sizes": sizes}
        for group in group_names:
            row[f"p_{group}"] = present[group] / sizes[group]
            row[f"N_{group}"] = sizes[group]
        rows.append(row)
    return group_names, rows


def _group_columns(group_names):
    return [column for group in group_names for column in (f"p_{group}", f"N_{group}")]


def _format(value) -> str:
    if value is None:
        return "NA"
    if isinstance(value, float):
        return repr(value)
    return str(value)


def _write(path: Path, columns, rows):
    with open(path, "w", encoding="utf-8", newline="") as handle:
        writer = csv.writer(handle, delimiter="\t")
        writer.writerow(columns)
        for row in rows:
            writer.writerow([_format(row[column]) for column in columns])


def enrichment_rows(occurrence: list[dict], qlambda=None) -> tuple[list[dict], dict]:
    """Add score, p- and q-values to occurrence rows, sorted by score (descending)."""
    if len(occurrence) < 2:
        raise ValueError(f"Enrichment needs at least two features; found {len(occurrence)}")
    rows = []
    for row in occurrence:
        groups = list(row["_present"])
        score, pvalue = rao_score_test([row["_present"][g] for g in groups], [row["_sizes"][g] for g in groups])
        rows.append({**row, "enrichment_score": max(0.0, score), "unadjusted_p_value": pvalue})
    q = storey_qvalues([row["unadjusted_p_value"] for row in rows], qlambda)
    for row, value in zip(rows, q["qvalues"] or [None] * len(rows)):
        row["adjusted_q_value"] = value
    rows.sort(key=lambda row: (-row["enrichment_score"], row["feature"]))
    return rows, {key: q[key] for key in ("pi0", "lambdas", "method")}


def _file_record(path) -> dict:
    path = Path(path)
    return {"path": str(path.resolve()), "sha256": hashlib.sha256(path.read_bytes()).hexdigest()}


def compare_groups(annotation_table, groups_file, output_dir, *, features=("ko",), gene_genome_map=None,
                   genome_column=None, ko_column="accepted_ko", database_dir=None, metabolic_pathways=None,
                   include_ungrouped=False, qlambda=None, verbose=True) -> dict[str, Path]:
    """Run the enrichment for each feature type and write its tables; returns the written paths."""
    features = list(dict.fromkeys(features))
    if qlambda is not None and not 0.05 <= qlambda < 1:
        raise ValueError("qlambda must be within [0.05, 1)")
    groups = read_groups(groups_file)
    by_type = read_genome_features(annotation_table, features, gene_genome_map=gene_genome_map,
                                   genome_column=genome_column, ko_column=ko_column,
                                   database_dir=database_dir, metabolic_pathways=metabolic_pathways)
    genomes = list(next(iter(by_type.values())))
    assigned, ungrouped = assign_groups(genomes, groups, include_ungrouped)
    if verbose and ungrouped and not include_ungrouped:
        print(f"[kolach] {len(ungrouped)} genome(s) without a group are excluded (use --include-ungrouped "
              f"to compare them as {UNGROUPED!r}), e.g. {ungrouped[0]}")

    out = Path(output_dir)
    out.mkdir(parents=True, exist_ok=True)
    paths: dict[str, Path] = {}
    summary = {}
    static = ["feature", "description", "associated_groups"]
    stats = ["enrichment_score", "unadjusted_p_value", "adjusted_q_value"]
    for feature_type in features:
        group_names, occurrence = occurrence_rows(by_type[feature_type], assigned)
        try:
            rows, q = enrichment_rows(occurrence, qlambda)
        except ValueError as error:
            raise ValueError(f"{feature_type}: {error}") from error
        paths[f"{feature_type}_occurrence"] = out / f"kolach_compare_{feature_type}_occurrence.tsv"
        paths[f"{feature_type}_enrichment"] = out / f"kolach_compare_{feature_type}_enrichment.tsv"
        _write(paths[f"{feature_type}_occurrence"], static + _group_columns(group_names), occurrence)
        _write(paths[f"{feature_type}_enrichment"],
               ["feature", "description", *stats, "associated_groups", *_group_columns(group_names)], rows)
        summary[feature_type] = {"features": len(rows), **q, "lambdas": [round(value, 10) for value in q["lambdas"]]}
        if q["pi0"] is None and verbose:
            print(f"[kolach] Warning: could not estimate pi0 for {feature_type}; q-values are NA")
        if verbose:
            print(f"[kolach] {feature_type}: {len(rows)} features tested; wrote {paths[f'{feature_type}_enrichment']}")

    group_members = {group: sorted(g for g, assigned_group in assigned.items() if assigned_group == group)
                     for group in sorted(set(assigned.values()))}
    inputs = {"annotations": annotation_table, "groups": groups_file, "genome_map": gene_genome_map,
              "metabolic_pathways": metabolic_pathways if "specialisation" in features else None,
              "kegg_hierarchy": _hierarchy_path(database_dir) if "pathway" in features else None}
    metadata = {
        "kolach_version": package_version(),
        "method": "Rao score test of a binomial GLM (presence ~ group); Storey q-values "
                  "(qvalue pi0est smoother, df=3), following anvi'o anvi-script-enrichment-stats",
        "citation": CITATION,
        "ko_column": ko_column, "genome_column": genome_column, "qlambda": qlambda,
        "include_ungrouped": include_ungrouped,
        "groups": group_members,
        "excluded_ungrouped_genomes": [] if include_ungrouped else ungrouped,
        "features": summary,
        "inputs": {name: _file_record(path) for name, path in inputs.items() if path is not None},
    }
    paths["metadata"] = out / "kolach_compare_metadata.json"
    paths["metadata"].write_text(json.dumps(metadata, indent=2) + "\n", encoding="utf-8")
    if verbose:
        print(f"[kolach] Please cite the enrichment method: {CITATION}")
    return paths
