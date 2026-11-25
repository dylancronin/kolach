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

from dataclasses import dataclass
import hashlib
import json
import math
import re
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.optimize import brentq
from scipy.stats import chi2

from kolach import package_version
from kolach.metabolism.specialise import parse_bool, parse_kos
from kolach.tables import (
    check_shape, parse_distinct, parse_table, raise_first_problem, read_table, scan_table, write_table,
)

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
#
# Read -> validate -> normalise into "presence" tables: one row per genome and
# feature, with columns genome, feature and description. Every input is kept
# as literal text, as `kolach annotate` wrote it.
# ---------------------------------------------------------------------------

PRESENCE_COLUMNS = ["genome", "feature", "description"]


@dataclass
class GenomeFeatures:
    """The annotated genomes (first-appearance order) and each feature type's presence table."""

    genomes: list[str]
    presence: dict[str, pd.DataFrame]


def read_groups(path) -> dict[str, str]:
    """genome -> group from an anvi'o groups-txt: genomes in the first column (any header) and a `group` column."""
    groups = _read_groups(path)
    return dict(zip(groups.index, groups))


def _read_groups(path) -> pd.Series:
    """Groups as a Series indexed by genome, in file order; names are stripped."""
    table = read_table(path)
    columns = list(table.columns)
    if "group" not in columns or len(columns) < 2 or columns[0] == "group":
        raise ValueError(f"Groups file {path} needs genome names in its first column and a 'group' column")
    genomes, groups = table[columns[0]].str.strip(), table["group"].str.strip()
    raise_first_problem([
        (genomes.eq("") | groups.eq(""), lambda row: f"Empty genome or group name in {path}"),
        (genomes.duplicated(), lambda row: f"Genome {genomes[row]!r} is listed more than once in {path}"),
    ])
    if table.empty:
        raise ValueError(f"No genomes in groups file {path}")
    return pd.Series(groups.to_numpy(), index=genomes.to_numpy(), name="group")


def _read_gene_genome_map(path) -> pd.Series:
    """gene -> genome (both stripped) from a gene_id/genome table; empty or repeated genes are errors."""
    table = read_table(path)
    if not {"gene_id", "genome"} <= set(table.columns):
        raise ValueError("Gene/genome map requires gene_id and genome columns")
    genes, genomes = table["gene_id"].str.strip(), table["genome"].str.strip()
    raise_first_problem([
        (genes.eq("") | genomes.eq(""), lambda row: f"Empty gene ID or genome in gene/genome map {path}"),
        (genes.duplicated(), lambda row: f"Gene {genes[row]!r} is listed more than once in {path}"),
    ])
    return pd.Series(genomes.to_numpy(), index=genes.to_numpy(), name="genome")


def _annotation_genomes(annotations: pd.DataFrame, header, gene_genome_map, genome_column) -> pd.Series:
    """The genome of each annotation row (same rules as `specialise.read_annotations`).

    Annotation gene IDs are matched to the map as written (unstripped); a genome
    column is used as written. Every row needs a gene and a genome, and a
    genome/gene pair may appear only once.
    """
    if gene_genome_map is not None:
        genomes = annotations["gene_id"].map(_read_gene_genome_map(gene_genome_map))
    else:
        genome_column = genome_column or "genome"
        if genome_column not in header:
            raise ValueError(f"Annotation table has no {genome_column!r} column; "
                             "give --gene-genome-map or --genome-column")
        genomes = annotations[genome_column]
    genes = annotations["gene_id"]
    pairs = pd.DataFrame({"genome": genomes, "gene_id": genes})
    raise_first_problem([
        (genes.eq("") | genomes.isna() | genomes.eq(""),
         lambda row: f"Missing gene or genome mapping for {genes[row]!r}"),
        (pairs.duplicated(), lambda row: f"Duplicate annotation for {genomes[row]}/{genes[row]}"),
    ])
    return genomes


def _sorted_kos(value: str) -> tuple:
    """KOs of one annotation cell, via the specialisation parser, in sorted order."""
    return tuple(sorted(parse_kos(value)))


def _cazy_families(value: str) -> tuple:
    """dbCAN families of one stripped dbcan_id cell; an empty ';'-separated part is malformed."""
    if value in ("", "-"):
        return ()
    families = [family.strip() for family in value.split(";")]
    if not all(families):
        raise ValueError("empty family")
    return tuple(families)


def _assignments(genomes: pd.Series, values: pd.Series, features_of: dict, descriptions) -> pd.DataFrame:
    """Rows of (genome, feature, description): one per feature of each row's value, in row order.

    `features_of` maps each distinct value to its tuple of features.
    """
    if all(len(features) <= 1 for features in features_of.values()):
        # At most one feature per value (e.g. accepted_ko): a lookup, without exploding rows.
        single = {value: features[0] if features else None for value, features in features_of.items()}
        table = pd.DataFrame({"genome": genomes, "feature": values.map(single), "description": descriptions})
    else:
        table = pd.DataFrame({"genome": genomes, "feature": values.map(features_of), "description": descriptions})
        table = table.explode("feature")
    return table[table["feature"].notna()].reset_index(drop=True)


def _first_usable_description(assignments: pd.DataFrame, keys) -> pd.DataFrame:
    """One row per `keys`, keeping the first description that is neither empty nor '-' (else '-')."""
    usable = assignments["description"].where(~assignments["description"].isin(["", "-"]))
    grouped = assignments.assign(description=usable).groupby(keys, sort=False)["description"].first()
    return grouped.fillna("-").reset_index()


def read_genome_features(annotation_table, features=("ko",), *, gene_genome_map=None, genome_column=None,
                         ko_column="accepted_ko", database_dir=None, metabolic_pathways=None) -> dict:
    """Features per genome: {feature_type: {genome: {feature_id: description}}}.

    Every genome in the annotation table is present for every feature type, even
    with no features, so that it counts towards its group's size.
    """
    found = _read_genome_features(annotation_table, features, gene_genome_map=gene_genome_map,
                                  genome_column=genome_column, ko_column=ko_column,
                                  database_dir=database_dir, metabolic_pathways=metabolic_pathways)
    result = {}
    for feature_type, presence in found.presence.items():
        by_genome = {genome: {} for genome in found.genomes}
        for genome, feature, description in zip(presence["genome"], presence["feature"], presence["description"]):
            by_genome[genome][feature] = description
        result[feature_type] = by_genome
    return result


def _read_genome_features(annotation_table, features, *, gene_genome_map, genome_column, ko_column,
                          database_dir, metabolic_pathways) -> GenomeFeatures:
    """Read and validate the annotation table once, then build each requested presence table.

    Checks run in the order the original row-by-row reader applied them, so
    malformed inputs fail with the same messages.
    """
    unknown = set(features) - set(FEATURE_TYPES)
    if unknown or not features:
        raise ValueError(f"Unknown feature type(s): {sorted(unknown)}; choose from {list(FEATURE_TYPES)}")

    shape = scan_table(annotation_table)
    check_shape(shape, annotation_table)
    header = shape.header
    if gene_genome_map is not None and genome_column is not None:
        raise ValueError("Choose a gene/genome map or a genome column, not both")
    if "gene_id" not in header:
        raise ValueError("Annotation table requires a gene_id column")
    # Every record was width-checked above; only the columns these features use are parsed.
    needs_kos = bool({"ko", "pathway"} & set(features))
    wanted = ["gene_id"]
    if gene_genome_map is None:
        wanted.append(genome_column or "genome")
    if needs_kos:
        wanted.append(ko_column)
    if "ko" in features and ko_column == "accepted_ko":
        wanted.append("definition")
    if "cazy" in features:
        wanted.append("dbcan_id")
    annotations = parse_table(annotation_table, shape,
                              columns=[column for column in dict.fromkeys(wanted) if column in header])

    genomes = _annotation_genomes(annotations, header, gene_genome_map, genome_column)
    genome_order = list(pd.unique(genomes))
    if needs_kos and ko_column not in header:
        raise ValueError(f"Annotation table has no KO column {ko_column!r}")
    if "cazy" in features and "dbcan_id" not in header:
        raise ValueError("Annotation table has no dbcan_id column; annotate with dbCAN (--databases ... dbcan)")
    pathway_map = kegg_pathways(_hierarchy_path(database_dir)) if "pathway" in features else {}

    # Per-row checks, in their original order: KO syntax, the single accepted KO, then dbCAN families.
    genes = annotations["gene_id"]
    checks = []
    if needs_kos:
        ko_values = annotations[ko_column]
        kos, ko_errors = parse_distinct(ko_values, _sorted_kos)
        checks.append((ko_values.isin(list(ko_errors)), lambda row: str(ko_errors[ko_values[row]])))
        if ko_column == "accepted_ko":
            # Strict single-KO policy: alternatives are never counted as a genome's KOs.
            several = [value for value, found in kos.items() if len(found) > 1]
            checks.append((ko_values.isin(several), lambda row: f"accepted_ko must be a single KO for {genes[row]}"))
    if "cazy" in features:
        dbcan_ids = annotations["dbcan_id"].str.strip()
        families, family_errors = parse_distinct(dbcan_ids, _cazy_families)
        checks.append((dbcan_ids.isin(list(family_errors)),
                       lambda row: f"Malformed dbcan_id for {genes[row]}: {dbcan_ids[row]!r}"))
    raise_first_problem(checks)

    presence = {}
    if "ko" in features:
        descriptions = annotations.get("definition", "-") if ko_column == "accepted_ko" else "-"
        assignments = _assignments(genomes, ko_values, kos, descriptions)
        presence["ko"] = _first_usable_description(assignments, ["genome", "feature"])
    if "pathway" in features:
        presence["pathway"] = _pathway_presence(_assignments(genomes, ko_values, kos, "-"), pathway_map)
    if "cazy" in features:
        presence["cazy"] = _assignments(genomes, dbcan_ids, families, "-").drop_duplicates(["genome", "feature"])
    if "specialisation" in features:
        presence["specialisation"] = _specialisation_presence(metabolic_pathways, genome_order)
    return GenomeFeatures(genome_order, {feature: presence[feature] for feature in features})


def _pathway_presence(ko_assignments: pd.DataFrame, pathway_map: dict) -> pd.DataFrame:
    """KEGG maps of each genome's KOs, in order of first appearance.

    As with the original dict.update, a map keeps the position of its first
    occurrence and the name from its last.
    """
    links = pd.DataFrame(
        [(ko, pathway, name) for ko, pathways in pathway_map.items() for pathway, name in pathways.items()],
        columns=["ko", "pathway", "name"])
    joined = ko_assignments[["genome", "feature"]].merge(links, left_on="feature", right_on="ko", how="inner")
    keys = ["genome", "pathway"]
    last_names = joined.drop_duplicates(keys, keep="last").set_index(keys)["name"]
    presence = joined.drop_duplicates(keys, keep="first")
    names = last_names.reindex(pd.MultiIndex.from_frame(presence[keys])).to_numpy()
    return pd.DataFrame({"genome": presence["genome"].to_numpy(), "feature": presence["pathway"].to_numpy(),
                         "description": names})


def _specialisation_presence(metabolic_pathways, genome_order) -> pd.DataFrame:
    """Called specialisation pathways per annotated genome; every annotated genome must have been assessed."""
    if metabolic_pathways is None:
        raise ValueError("The specialisation feature needs a kolach_metabolic_pathways.tsv table")
    shape = scan_table(metabolic_pathways)
    check_shape(shape, metabolic_pathways)
    if not {"genome", "pathway", "called"} <= set(shape.header):
        raise ValueError(f"{metabolic_pathways} needs genome, pathway and called columns")
    calls = parse_table(metabolic_pathways, shape, columns=["genome", "pathway", "called"])
    # Rows for genomes outside the annotation table are ignored, including their `called` values.
    calls = calls[calls["genome"].isin(genome_order)]
    called, errors = parse_distinct(calls["called"], parse_bool)
    raise_first_problem([(calls["called"].isin(list(errors)), lambda row: str(errors[calls.at[row, "called"]]))])
    missing = [genome for genome in genome_order if genome not in set(calls["genome"])]
    if missing:
        raise ValueError(f"{len(missing)} genome(s) have no rows in {metabolic_pathways}, e.g. {missing[0]!r}")
    present = calls[calls["called"].map(called).astype(bool)]
    return (pd.DataFrame({"genome": present["genome"], "feature": present["pathway"], "description": "-"})
            .drop_duplicates(["genome", "feature"]).reset_index(drop=True))


def _hierarchy_path(database_dir) -> Path:
    from kolach.pathways import download_kegg_hierarchy, is_valid_hierarchy_json

    path = Path(database_dir) / "ko00001.json"
    return path if is_valid_hierarchy_json(path) else download_kegg_hierarchy(database_dir)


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


def assign_groups(genomes, groups: dict[str, str], include_ungrouped=False) -> tuple[dict[str, str], list[str]]:
    """Map annotated genomes to groups; return (genome -> group, ungrouped genomes)."""
    assigned, ungrouped = _assign_groups(list(genomes), pd.Series(groups, dtype=object), include_ungrouped)
    return dict(zip(assigned.index, assigned)), ungrouped


def _assign_groups(genomes: list[str], groups: pd.Series, include_ungrouped) -> tuple[pd.Series, list[str]]:
    """Groups of the annotated genomes (genome order; ungrouped ones last as UNGROUPED when included)."""
    annotated = set(genomes)
    missing = [genome for genome in groups.index if genome not in annotated]
    if missing:
        raise ValueError(f"{len(missing)} genome(s) in the groups file are not in the annotation table, "
                         f"e.g. {missing[0]!r}")
    grouped = [genome for genome in genomes if genome in groups.index]
    ungrouped = [genome for genome in genomes if genome not in groups.index]
    assigned = groups.reindex(grouped)
    if include_ungrouped:
        if (groups == UNGROUPED).any() and ungrouped:
            raise ValueError(f"Group name {UNGROUPED!r} is reserved for --include-ungrouped")
        assigned = pd.concat([assigned, pd.Series(UNGROUPED, index=ungrouped, dtype=object)])
    if assigned.nunique() < 2:
        raise ValueError("Enrichment needs at least two groups of genomes")
    return assigned, ungrouped


# ---------------------------------------------------------------------------
# Tables
#
# Process -> write: presence tables become per-feature group counts
# (occurrence), which feed the statistics above (enrichment).
# ---------------------------------------------------------------------------

@dataclass
class Occurrence:
    """Per-feature group counts. `table` holds the occurrence columns; `present` the
    counts (features x groups, same row order); `sizes` the genomes per group."""

    group_names: list[str]
    table: pd.DataFrame
    present: pd.DataFrame
    sizes: pd.Series


def _group_columns(group_names):
    return [column for group in group_names for column in (f"p_{group}", f"N_{group}")]


def _occurrence(presence: pd.DataFrame, genome_order: list[str], assigned: pd.Series) -> Occurrence:
    """Group proportions per feature, in anvi'o's layout, sorted by feature.

    Group sizes count genomes, not annotation rows. As in anvi'o, a feature
    found only in genomes without a group still gets a row (present in no
    group: score 0, p-value 1) and counts towards the q-values.
    """
    group_names = sorted(set(assigned))
    sizes = assigned.value_counts().reindex(group_names)

    # A feature's description is the first usable one in genome order.
    genome_rank = pd.Series(range(len(genome_order)), index=genome_order)
    by_genome = presence.iloc[np.argsort(genome_rank.reindex(presence["genome"]).to_numpy(), kind="stable")]
    descriptions = _first_usable_description(by_genome[["feature", "description"]], ["feature"])
    descriptions = descriptions.set_index("feature")["description"]

    features = sorted(presence["feature"].unique())
    grouped = presence.assign(group=presence["genome"].map(assigned)).dropna(subset=["group"])
    present = (grouped.groupby(["feature", "group"]).size().unstack(fill_value=0)
               .reindex(index=features, columns=group_names, fill_value=0).astype("int64"))

    proportions = present / sizes
    pooled = present.sum(axis=1) / sizes.sum()
    enriched = proportions.gt(pooled, axis=0)
    table = pd.DataFrame({
        "feature": features,
        "description": descriptions.reindex(features).to_numpy(),
        "associated_groups": [",".join(group for group, hit in zip(group_names, row) if hit) or "-"
                              for row in enriched.itertuples(index=False)],
    })
    for group in group_names:
        table[f"p_{group}"] = proportions[group].to_numpy()
        table[f"N_{group}"] = int(sizes[group])
    return Occurrence(group_names, table, present.reset_index(drop=True), sizes)


def occurrence_rows(genome_features: dict[str, dict[str, str]], assigned: dict[str, str]) -> tuple[list, list]:
    """Per-feature group proportions in anvi'o's layout; returns (group names, rows)."""
    presence = pd.DataFrame(
        [(genome, feature, description) for genome, found in genome_features.items()
         for feature, description in found.items()], columns=PRESENCE_COLUMNS)
    occurrence = _occurrence(presence, list(genome_features), pd.Series(assigned, dtype=object))
    sizes = {group: int(size) for group, size in occurrence.sizes.items()}
    group_columns = _group_columns(occurrence.group_names)
    rows = []
    for row, present in zip(occurrence.table.to_dict("records"), occurrence.present.to_dict("records")):
        # The historical key order: identifiers, the counts, then the group columns.
        rows.append({**{key: row[key] for key in ("feature", "description", "associated_groups")},
                     "_present": present, "_sizes": sizes, **{key: row[key] for key in group_columns}})
    return occurrence.group_names, rows


def _test_features(present: pd.DataFrame, sizes: pd.Series, qlambda=None) -> tuple[list, list, dict]:
    """Rao score, p-value per feature (row of `present`), and Storey q-values over all of them."""
    if len(present) < 2:
        raise ValueError(f"Enrichment needs at least two features; found {len(present)}")
    totals = sizes.reindex(present.columns).tolist()
    scores, pvalues = [], []
    for counts in present.itertuples(index=False, name=None):
        score, pvalue = rao_score_test(counts, totals)
        scores.append(max(0.0, score))
        pvalues.append(pvalue)
    q = storey_qvalues(pvalues, qlambda)
    return scores, pvalues, q


def _enrichment(occurrence: Occurrence, qlambda=None) -> tuple[pd.DataFrame, dict]:
    """Occurrence columns plus score, p- and q-values, sorted by score (descending), then feature."""
    scores, pvalues, q = _test_features(occurrence.present, occurrence.sizes, qlambda)
    table = occurrence.table.assign(enrichment_score=scores, unadjusted_p_value=pvalues,
                                    adjusted_q_value=q["qvalues"] or [None] * len(scores))
    table = table.sort_values(["enrichment_score", "feature"], ascending=[False, True])
    return table, {key: q[key] for key in ("pi0", "lambdas", "method")}


def enrichment_rows(occurrence: list[dict], qlambda=None) -> tuple[list[dict], dict]:
    """Add score, p- and q-values to occurrence rows, sorted by score (descending)."""
    if len(occurrence) < 2:
        raise ValueError(f"Enrichment needs at least two features; found {len(occurrence)}")
    present = pd.DataFrame([row["_present"] for row in occurrence])
    scores, pvalues, q = _test_features(present, pd.Series(occurrence[0]["_sizes"]), qlambda)
    rows = [{**row, "enrichment_score": score, "unadjusted_p_value": pvalue, "adjusted_q_value": value}
            for row, score, pvalue, value in zip(occurrence, scores, pvalues, q["qvalues"] or [None] * len(scores))]
    rows.sort(key=lambda row: (-row["enrichment_score"], row["feature"]))
    return rows, {key: q[key] for key in ("pi0", "lambdas", "method")}


def _python_float_repr(value) -> str:
    return repr(float(value))


def _write_compare_table(table: pd.DataFrame, path: Path, columns) -> None:
    # Historical format: csv.writer's default CRLF line endings, floats as the
    # repr() of Python floats, missing q-values as NA.
    write_table(table, path, columns=columns, lineterminator="\r\n", na_rep="NA", float_format=_python_float_repr)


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
    groups = _read_groups(groups_file)
    found = _read_genome_features(annotation_table, features, gene_genome_map=gene_genome_map,
                                  genome_column=genome_column, ko_column=ko_column,
                                  database_dir=database_dir, metabolic_pathways=metabolic_pathways)
    assigned, ungrouped = _assign_groups(found.genomes, groups, include_ungrouped)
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
        occurrence = _occurrence(found.presence[feature_type], found.genomes, assigned)
        try:
            enrichment, q = _enrichment(occurrence, qlambda)
        except ValueError as error:
            raise ValueError(f"{feature_type}: {error}") from error
        group_columns = _group_columns(occurrence.group_names)
        paths[f"{feature_type}_occurrence"] = out / f"kolach_compare_{feature_type}_occurrence.tsv"
        paths[f"{feature_type}_enrichment"] = out / f"kolach_compare_{feature_type}_enrichment.tsv"
        _write_compare_table(occurrence.table, paths[f"{feature_type}_occurrence"], static + group_columns)
        _write_compare_table(enrichment, paths[f"{feature_type}_enrichment"],
                             ["feature", "description", *stats, "associated_groups", *group_columns])
        summary[feature_type] = {"features": len(enrichment), **q,
                                 "lambdas": [round(value, 10) for value in q["lambdas"]]}
        if q["pi0"] is None and verbose:
            print(f"[kolach] Warning: could not estimate pi0 for {feature_type}; q-values are NA")
        if verbose:
            print(f"[kolach] {feature_type}: {len(enrichment)} features tested; "
                  f"wrote {paths[f'{feature_type}_enrichment']}")

    group_members = {group: sorted(members.index) for group, members in assigned.groupby(assigned, sort=True)}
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
