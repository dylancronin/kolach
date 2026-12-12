"""Functional enrichment across groups of genomes (`kolach compare`).

A Python port of anvi'o's `anvi-compute-functional-enrichment-across-genomes`
(Shaiber, Willis et al. 2020, https://doi.org/10.1186/s13059-020-02195-w). For
each feature (KO, KEGG pathway or module, CAZy family, or specialisation pathway), the
number of genomes in each group that carry it is tested with the Rao score test
of a binomial GLM, `cbind(x, N - x) ~ group`, against the intercept-only model.
With one categorical predictor this score statistic is Pearson's chi-square on
the group x (present, absent) table, with (groups - 1) degrees of freedom.
p-values are converted to Storey q-values with the procedure in anvi'o's
`anvi-script-enrichment-stats`, ported from R qvalue 2.34.0 (`pi0est` with
`pi0.method="smoother"` and `smooth.df=3`, then `qvalue`).
"""

from collections import Counter
from dataclasses import dataclass
import hashlib
import json
import math
import re
from pathlib import Path

import numpy as np
import polars as pl
from scipy.optimize import brentq
from scipy.stats import chi2

from kolach import package_version
from kolach.metabolism.modules import MODULE_ID
from kolach.metabolism.specialise import parse_bool, parse_kos
from kolach.run.layout import ANNOTATIONS, read_path
from kolach.run.metadata import load_genome_metadata
from kolach.utils.logging import get_logger
from kolach.utils.tables import (
    check_shape, lookup, parse_distinct, parse_table, raise_first_problem, read_table, repeated_rows, scan_table, strip,
    write_table,
)

logger = get_logger(__name__)

FEATURE_TYPES = ("ko", "pathway", "cazy", "specialisation", "module", "cazy-substrate")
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

PRESENCE_SCHEMA = {"genome": pl.String, "feature": pl.String, "description": pl.String}


@dataclass
class GenomeFeatures:
    """The annotated genomes (first-appearance order) and each feature type's presence table."""

    genomes: list[str]
    presence: dict[str, pl.DataFrame]


def read_groups(path) -> dict[str, str]:
    """genome -> group from an anvi'o groups-txt: genomes in the first column (any header) and a `group` column."""
    table = read_table(path)
    columns = table.columns
    if "group" not in columns or len(columns) < 2 or columns[0] == "group":
        raise ValueError(f"Groups file {path} needs genome names in its first column and a 'group' column")
    genomes, groups = strip(table[columns[0]]), strip(table["group"])
    raise_first_problem([
        ((genomes == "") | (groups == ""), lambda row: f"Empty genome or group name in {path}"),
        (~genomes.is_first_distinct(), lambda row: f"Genome {genomes[row]!r} is listed more than once in {path}"),
    ])
    if table.is_empty():
        raise ValueError(f"No genomes in groups file {path}")
    return dict(zip(genomes, groups))


def read_groups_from_metadata(path, group_column: str) -> dict[str, str]:
    """genome -> group from a metadata TSV using `group_column` via `load_genome_metadata`.

    Genomes with an empty or '-' value in `group_column` are left ungrouped.
    """
    col = (group_column or "").strip()
    if not col:
        raise ValueError("--group-column cannot be empty")
    meta = load_genome_metadata(path, missing_value="")
    if col not in meta.columns:
        available = ", ".join(meta.columns) or "(none)"
        raise ValueError(
            f"Group column {col!r} not found in metadata file {meta.path}; available columns: {available}"
        )
    if not meta.rows:
        raise ValueError(f"No genomes in metadata file {meta.path}")
    groups = {
        genome: record[col]
        for genome, record in meta.rows.items()
        if record[col] and record[col] != "-"
    }
    if not groups:
        raise ValueError(f"No non-empty group values in column {col!r} of metadata file {meta.path}")
    return groups


def _annotation_genomes(annotations: pl.DataFrame, header, genome_column) -> pl.Series:
    """The genome of each annotation row (same rules as `specialise.read_annotations`).

    The genome column is used as written. Every row needs a gene and a genome,
    and a genome/gene pair may appear only once.
    """
    genes = annotations["gene_id"]
    genome_column = genome_column or "genome"
    if genome_column not in header:
        raise ValueError(f"Annotation table has no {genome_column!r} column; annotate several genomes together "
                         "(one FASTA per genome) or give --genome-column")
    genomes = annotations[genome_column]
    raise_first_problem([
        ((genes == "") | genomes.is_null() | (genomes == ""),
         lambda row: f"Missing gene or genome mapping for {genes[row]!r}"),
        (repeated_rows(genomes, genes), lambda row: f"Duplicate annotation for {genomes[row]}/{genes[row]}"),
    ])
    return genomes.alias("genome")


def _sorted_kos(value: str) -> list:
    """KOs of one annotation cell, via the specialisation parser, in sorted order."""
    return sorted(parse_kos(value))


def _cazy_families(value: str) -> list:
    """dbCAN families of one stripped dbcan_id cell; an empty ';'-separated part is malformed."""
    if value in ("", "-"):
        return []
    families = [family.strip() for family in value.split(";")]
    if not all(families):
        raise ValueError("empty family")
    return families


def _assignments(genomes: pl.Series, values: pl.Series, features_of: dict, descriptions) -> pl.DataFrame:
    """Rows of (genome, feature, description): one per feature of each row's value, in row order.

    `features_of` maps each distinct value to its list of features.
    """
    description = descriptions if isinstance(descriptions, pl.Series) else pl.lit(descriptions, pl.String)
    return (pl.DataFrame({"genome": genomes, "feature": lookup(values, features_of, dtype=pl.List(pl.String))})
            .with_columns(description=description)
            .explode("feature")
            .drop_nulls("feature"))


def _first_usable_description(assignments: pl.DataFrame, keys) -> pl.DataFrame:
    """One row per `keys`, keeping the first description that is neither empty nor '-' (else '-')."""
    usable = pl.col("description").filter(~pl.col("description").is_in(["", "-"]))
    return (assignments.group_by(keys, maintain_order=True)
            .agg(usable.first().fill_null("-")))


def read_genome_features(annotation_table, features=("ko",), *, genome_column=None,
                         ko_column="accepted_ko", database_dir=None, metabolic_pathways=None,
                         modules_table=None, cazy_substrates_table=None) -> dict:
    """Features per genome: {feature_type: {genome: {feature_id: description}}}.

    Every genome in the annotation table is present for every feature type, even
    with no features, so that it counts towards its group's size.
    """
    found = _read_genome_features(annotation_table, features,
                                  genome_column=genome_column, ko_column=ko_column,
                                  database_dir=database_dir, metabolic_pathways=metabolic_pathways,
                                  modules_table=modules_table,
                                  cazy_substrates_table=cazy_substrates_table)
    result = {}
    for feature_type, presence in found.presence.items():
        by_genome = {genome: {} for genome in found.genomes}
        for genome, feature, description in presence.select(list(PRESENCE_SCHEMA)).iter_rows():
            by_genome[genome][feature] = description
        result[feature_type] = by_genome
    return result


def _read_genome_features(annotation_table, features, *, genome_column, ko_column,
                          database_dir, metabolic_pathways, modules_table,
                          cazy_substrates_table=None) -> GenomeFeatures:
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
    if "gene_id" not in header:
        raise ValueError("Annotation table requires a gene_id column")
    # Every record was width-checked above; only the columns these features use are parsed.
    needs_kos = bool({"ko", "pathway"} & set(features))
    wanted = ["gene_id", genome_column or "genome"]
    if needs_kos:
        wanted.append(ko_column)
    if "ko" in features and ko_column == "accepted_ko":
        wanted.append("definition")
    if "cazy" in features:
        wanted.append("dbcan_id")
    annotations = parse_table(annotation_table, shape,
                              columns=[column for column in dict.fromkeys(wanted) if column in header])

    genomes = _annotation_genomes(annotations, header, genome_column)
    genome_order = genomes.unique(maintain_order=True).to_list()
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
        checks.append((ko_values.is_in(list(ko_errors)), lambda row: str(ko_errors[ko_values[row]])))
        if ko_column == "accepted_ko":
            # Strict single-KO policy: alternatives are never counted as a genome's KOs.
            several = [value for value, found in kos.items() if len(found) > 1]
            checks.append((ko_values.is_in(several), lambda row: f"accepted_ko must be a single KO for {genes[row]}"))
    if "cazy" in features:
        dbcan_ids = strip(annotations["dbcan_id"])
        families, family_errors = parse_distinct(dbcan_ids, _cazy_families)
        checks.append((dbcan_ids.is_in(list(family_errors)),
                       lambda row: f"Malformed dbcan_id for {genes[row]}: {dbcan_ids[row]!r}"))
    raise_first_problem(checks)

    presence = {}
    if "ko" in features:
        # Only accepted calls take their KO's definition (with another KO column, `definition` could
        # even be the genome column).
        descriptions = annotations["definition"] if ko_column == "accepted_ko" and "definition" in header else "-"
        assignments = _assignments(genomes, ko_values, kos, descriptions)
        presence["ko"] = _first_usable_description(assignments, ["genome", "feature"])
    if "pathway" in features:
        presence["pathway"] = _pathway_presence(_assignments(genomes, ko_values, kos, "-"), pathway_map)
    if "cazy" in features:
        presence["cazy"] = (_assignments(genomes, dbcan_ids, families, "-")
                            .unique(["genome", "feature"], keep="first", maintain_order=True))
    if "specialisation" in features:
        if metabolic_pathways is None:
            raise ValueError("The specialisation feature needs a kolach_metabolic_pathways.tsv table")
        presence["specialisation"] = _specialisation_presence(metabolic_pathways, genome_order)
    if "module" in features:
        if modules_table is None:
            raise ValueError("The module feature needs a kolach_kegg_modules.tsv table")
        presence["module"] = _module_presence(modules_table, genome_order)
    if "cazy-substrate" in features:
        if cazy_substrates_table is None:
            raise ValueError("The cazy-substrate feature needs a kolach_cazy_substrates.tsv table")
        presence["cazy-substrate"] = _cazy_substrate_presence(cazy_substrates_table, genome_order)
    return GenomeFeatures(genome_order, {feature: presence[feature] for feature in features})


def _pathway_presence(ko_assignments: pl.DataFrame, pathway_map: dict) -> pl.DataFrame:
    """KEGG maps of each genome's KOs, in order of first appearance.

    As with the original dict.update, a map keeps the position of its first
    occurrence and the name from its last.
    """
    links = pl.DataFrame(
        [(ko, pathway, name) for ko, pathways in pathway_map.items() for pathway, name in pathways.items()],
        schema={"ko": pl.String, "pathway": pl.String, "name": pl.String}, orient="row")
    return (ko_assignments.select("genome", "feature")
            .join(links, left_on="feature", right_on="ko", how="inner", maintain_order="left_right")
            .group_by("genome", "pathway", maintain_order=True)
            .agg(pl.col("name").last())
            .select("genome", feature="pathway", description="name"))


def _read_called_rows(table, genome_order, columns: list[str], bool_parser,
                      *, optional_columns: list[str] = ()) -> tuple[pl.DataFrame, dict]:
    """Read and validate a genome-level call table for the annotated genomes."""
    shape = scan_table(table)
    check_shape(shape, table)
    if not set(columns) <= set(shape.header):
        required = ", ".join(columns[:-1]) + " and " + columns[-1]
        raise ValueError(f"{table} needs {required} columns")
    present_optional = [column for column in optional_columns if column in shape.header]
    calls = parse_table(table, shape, columns=columns + present_optional)
    # Rows for genomes outside the annotation table are ignored, including their `called` values.
    calls = calls.filter(pl.col("genome").is_in(genome_order))
    called, errors = parse_distinct(calls["called"], bool_parser)
    raise_first_problem([(calls["called"].is_in(list(errors)), lambda row: str(errors[calls["called"][row]]))])
    assessed = set(calls["genome"])
    missing = [genome for genome in genome_order if genome not in assessed]
    if missing:
        raise ValueError(f"{len(missing)} genome(s) have no rows in {table}, e.g. {missing[0]!r}")
    return calls, called


def _specialisation_presence(metabolic_pathways, genome_order) -> pl.DataFrame:
    """Called AnnoGuild specialisation pathways per annotated genome."""
    calls, called = _read_called_rows(metabolic_pathways, genome_order, ["genome", "pathway", "called"], parse_bool)
    return (calls.filter(lookup(calls["called"], called, dtype=pl.Boolean))
            .select("genome", feature="pathway", description=pl.lit("-", pl.String))
            .unique(["genome", "feature"], keep="first", maintain_order=True))


def _cazy_substrate_presence(cazy_substrates_table, genome_order) -> pl.DataFrame:
    """Called CAZy substrates per annotated genome."""
    calls, called = _read_called_rows(
        cazy_substrates_table,
        genome_order,
        ["genome", "substrate", "called"],
        parse_bool,
        optional_columns=["dram2_rules"],
    )
    description = pl.col("dram2_rules") if "dram2_rules" in calls.columns else pl.lit("-", pl.String)
    return (calls.filter(lookup(calls["called"], called, dtype=pl.Boolean))
            .select("genome", feature="substrate", description=description)
            .unique(["genome", "feature"], keep="first", maintain_order=True))


def _module_presence(modules_table, genome_order) -> pl.DataFrame:
    """Called KEGG modules per annotated genome, requiring a consistent module inventory."""
    calls, called = _read_called_rows(
        modules_table, genome_order, ["genome", "module_id", "called", "module_name"], _parse_module_call
    )
    _require_complete_module_assessments(calls, modules_table)
    return (calls.filter(lookup(calls["called"], called, dtype=pl.Boolean))
            .select("genome", feature="module_id", description="module_name")
            .unique(["genome", "feature"], keep="first", maintain_order=True))


def _parse_module_call(value: str) -> bool:
    if value.strip().lower() not in {"true", "false", "1", "0"}:
        raise ValueError(f"Expected a Boolean module call, got {value!r}")
    return parse_bool(value)


def _require_complete_module_assessments(calls: pl.DataFrame, table) -> None:
    genomes, ids = calls["genome"], calls["module_id"]
    raise_first_problem([
        (~ids.str.contains(f"^{MODULE_ID.pattern}$"),
         lambda row: f"Invalid KEGG module ID {ids[row]!r} in {table}"),
        (repeated_rows(genomes, ids),
         lambda row: f"Duplicate assessment for genome {genomes[row]!r}, module {ids[row]} in {table}"),
    ])
    expected = set(ids)
    # With unique genome/module pairs, the full count guarantees an assessment for each module.
    for genome, count in calls.group_by("genome", maintain_order=True).len().iter_rows():
        if count != len(expected):
            observed = set(calls.filter(pl.col("genome") == genome)["module_id"])
            missing = min(expected - observed)
            raise ValueError(f"Genome {genome!r} has no assessment for KEGG module {missing} in {table}; "
                             "use the same module inventory for every genome")


def _hierarchy_path(database_dir) -> Path:
    from kolach.kegg.pathways import download_kegg_hierarchy, is_valid_hierarchy_json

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
    """Map annotated genomes to groups; return (genome -> group in genome order, ungrouped genomes).

    With `include_ungrouped`, ungrouped genomes follow the grouped ones as UNGROUPED.
    """
    genomes = list(genomes)
    annotated = set(genomes)
    missing = [genome for genome in groups if genome not in annotated]
    if missing:
        raise ValueError(f"{len(missing)} genome(s) in the groups file are not in the annotation table, "
                         f"e.g. {missing[0]!r}")
    assigned = {genome: groups[genome] for genome in genomes if genome in groups}
    ungrouped = [genome for genome in genomes if genome not in groups]
    if include_ungrouped:
        if UNGROUPED in groups.values() and ungrouped:
            raise ValueError(f"Group name {UNGROUPED!r} is reserved for --include-ungrouped")
        assigned.update(dict.fromkeys(ungrouped, UNGROUPED))
    if len(set(assigned.values())) < 2:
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
    table: pl.DataFrame
    present: np.ndarray
    sizes: dict[str, int]


def _group_columns(group_names):
    return [column for group in group_names for column in (f"p_{group}", f"N_{group}")]


def _occurrence(presence: pl.DataFrame, genome_order: list[str], assigned: dict[str, str]) -> Occurrence:
    """Group proportions per feature, in anvi'o's layout, sorted by feature.

    Group sizes count genomes, not annotation rows. As in anvi'o, a feature
    found only in genomes without a group still gets a row (present in no
    group: score 0, p-value 1) and counts towards the q-values.
    """
    group_names = sorted(set(assigned.values()))
    genomes_per_group = Counter(assigned.values())
    sizes = {group: genomes_per_group[group] for group in group_names}

    # A feature's description is the first usable one in genome order.
    genome_rank = {genome: rank for rank, genome in enumerate(genome_order)}
    by_genome = presence.sort(lookup(presence["genome"], genome_rank, dtype=pl.Int64), maintain_order=True)
    descriptions = dict(_first_usable_description(by_genome.select("feature", "description"), ["feature"]).iter_rows())

    # Count the genomes of each group that carry each feature (presence rows are distinct genome/feature
    # pairs), as a features x groups matrix. Group names are arbitrary text, so they are kept out of
    # column names until the output table.
    features = sorted(presence["feature"].unique().to_list())
    feature_row = {feature: row for row, feature in enumerate(features)}
    group_column = {group: column for column, group in enumerate(group_names)}
    counts = (presence.with_columns(group=lookup(presence["genome"], assigned, dtype=pl.String))
              .drop_nulls("group")
              .group_by("feature", "group").len())
    present = np.zeros((len(features), len(group_names)), dtype=np.int64)
    for feature, group, count in counts.iter_rows():
        present[feature_row[feature], group_column[group]] = count

    group_sizes = np.array([sizes[group] for group in group_names])
    proportions = present / group_sizes
    pooled = present.sum(axis=1) / group_sizes.sum()
    enriched = proportions > pooled[:, None]
    table = pl.DataFrame({
        "feature": features,
        "description": [descriptions[feature] for feature in features],
        "associated_groups": [",".join(group for group, hit in zip(group_names, row) if hit) or "-"
                              for row in enriched.tolist()],
    }, schema={"feature": pl.String, "description": pl.String, "associated_groups": pl.String})
    for index, group in enumerate(group_names):
        table = table.with_columns(pl.Series(f"p_{group}", proportions[:, index], dtype=pl.Float64),
                                   pl.lit(sizes[group], pl.Int64).alias(f"N_{group}"))
    return Occurrence(group_names, table, present, sizes)


def occurrence_rows(genome_features: dict[str, dict[str, str]], assigned: dict[str, str]) -> tuple[list, list]:
    """Per-feature group proportions in anvi'o's layout; returns (group names, rows)."""
    presence = pl.DataFrame(
        [(genome, feature, description) for genome, found in genome_features.items()
         for feature, description in found.items()], schema=PRESENCE_SCHEMA, orient="row")
    occurrence = _occurrence(presence, list(genome_features), dict(assigned))
    group_columns = _group_columns(occurrence.group_names)
    rows = []
    for row, present in zip(occurrence.table.to_dicts(), occurrence.present.tolist()):
        # The historical key order: identifiers, the counts, then the group columns.
        rows.append({**{key: row[key] for key in ("feature", "description", "associated_groups")},
                     "_present": dict(zip(occurrence.group_names, present)), "_sizes": dict(occurrence.sizes),
                     **{key: row[key] for key in group_columns}})
    return occurrence.group_names, rows


def _test_features(counts, totals, qlambda=None) -> tuple[list, list, dict]:
    """Rao score and p-value per feature (`counts[i]` of `totals[i]` genomes), and Storey q-values over all."""
    scores, pvalues = [], []
    for present, sizes in zip(counts, totals):
        score, pvalue = rao_score_test(present, sizes)
        scores.append(max(0.0, score))
        pvalues.append(pvalue)
    return scores, pvalues, storey_qvalues(pvalues, qlambda)


def _enrichment(occurrence: Occurrence, qlambda=None) -> tuple[pl.DataFrame, dict]:
    """Occurrence columns plus score, p- and q-values, sorted by score (descending), then feature."""
    if len(occurrence.present) < 2:
        raise ValueError(f"Enrichment needs at least two features; found {len(occurrence.present)}")
    sizes = [occurrence.sizes[group] for group in occurrence.group_names]
    scores, pvalues, q = _test_features(occurrence.present.tolist(), [sizes] * len(occurrence.present), qlambda)
    table = occurrence.table.with_columns(
        pl.Series("enrichment_score", scores, dtype=pl.Float64),
        pl.Series("unadjusted_p_value", pvalues, dtype=pl.Float64),
        pl.Series("adjusted_q_value", q["qvalues"] or [None] * len(scores), dtype=pl.Float64))
    table = table.sort(["enrichment_score", "feature"], descending=[True, False], maintain_order=True)
    return table, {key: q[key] for key in ("pi0", "lambdas", "method")}


def enrichment_rows(occurrence: list[dict], qlambda=None) -> tuple[list[dict], dict]:
    """Add score, p- and q-values to occurrence rows, sorted by score (descending)."""
    if len(occurrence) < 2:
        raise ValueError(f"Enrichment needs at least two features; found {len(occurrence)}")
    counts = [list(row["_present"].values()) for row in occurrence]
    totals = [[row["_sizes"][group] for group in row["_present"]] for row in occurrence]
    scores, pvalues, q = _test_features(counts, totals, qlambda)
    rows = [{**row, "enrichment_score": score, "unadjusted_p_value": pvalue, "adjusted_q_value": value}
            for row, score, pvalue, value in zip(occurrence, scores, pvalues, q["qvalues"] or [None] * len(scores))]
    rows.sort(key=lambda row: (-row["enrichment_score"], row["feature"]))
    return rows, {key: q[key] for key in ("pi0", "lambdas", "method")}


def _write_compare_table(table: pl.DataFrame, path: Path, columns) -> None:
    # Historical format: csv.writer's default CRLF line endings, floats as their
    # repr(), missing q-values as NA.
    write_table(table, path, columns=columns, lineterminator="\r\n", na_rep="NA", float_format=repr)


def _file_record(path) -> dict:
    path = Path(path)
    return {"path": str(path.resolve()), "sha256": hashlib.sha256(path.read_bytes()).hexdigest()}


def resolve_compare_inputs(*, annotation_dir=None, annotation_table=None, features=("ko",),
                           metabolic_pathways=None, modules_table=None, cazy_substrates_table=None):
    """Resolve `compare` table paths from `--annotation-dir`, with explicit flags overriding."""
    if annotation_table is None and annotation_dir is None:
        raise ValueError("Provide either annotation_table or annotation_dir")
    if annotation_dir is not None:
        directory = Path(annotation_dir).expanduser()
        if not directory.is_dir():
            raise FileNotFoundError(f"--annotation-dir not found or not a directory: {directory}")
        if annotation_table is None:
            candidate = read_path(directory, ANNOTATIONS)
            if not candidate.is_file():
                raise FileNotFoundError(f"{candidate} not found in --annotation-dir {directory}")
            annotation_table = candidate
        if metabolic_pathways is None and "specialisation" in features:
            candidate = read_path(directory, "kolach_metabolic_pathways.tsv")
            if candidate.is_file():
                metabolic_pathways = candidate
        if modules_table is None and "module" in features:
            candidate = read_path(directory, "kolach_kegg_modules.tsv")
            if candidate.is_file():
                modules_table = candidate
        if cazy_substrates_table is None and "cazy-substrate" in features:
            candidate = read_path(directory, "kolach_cazy_substrates.tsv")
            if candidate.is_file():
                cazy_substrates_table = candidate
    return annotation_table, metabolic_pathways, modules_table, cazy_substrates_table


def compare_groups(annotation_table, groups_file, output_dir, *, annotation_dir=None, features=("ko",),
                   genome_column=None, ko_column="accepted_ko", database_dir=None,
                   metabolic_pathways=None, modules_table=None, cazy_substrates_table=None,
                   metadata_file=None, group_column=None,
                   include_ungrouped=False, qlambda=None, verbose=True) -> dict[str, Path]:
    """Run the enrichment for each feature type and write its tables; returns the written paths."""
    features = list(dict.fromkeys(features))
    annotation_table, metabolic_pathways, modules_table, cazy_substrates_table = resolve_compare_inputs(
        annotation_dir=annotation_dir,
        annotation_table=annotation_table,
        features=features,
        metabolic_pathways=metabolic_pathways,
        modules_table=modules_table,
        cazy_substrates_table=cazy_substrates_table,
    )
    if qlambda is not None and not 0.05 <= qlambda < 1:
        raise ValueError("qlambda must be within [0.05, 1)")
    if groups_file is not None and (metadata_file is not None or group_column is not None):
        raise ValueError("Provide either --groups or --metadata with --group-column, not both")
    if groups_file is not None:
        groups = read_groups(groups_file)
    elif metadata_file is not None and group_column is not None:
        groups = read_groups_from_metadata(metadata_file, group_column)
    else:
        raise ValueError("Provide either --groups or both --metadata and --group-column")
    found = _read_genome_features(annotation_table, features,
                                  genome_column=genome_column, ko_column=ko_column,
                                  database_dir=database_dir, metabolic_pathways=metabolic_pathways,
                                  modules_table=modules_table,
                                  cazy_substrates_table=cazy_substrates_table)
    assigned, ungrouped = assign_groups(found.genomes, groups, include_ungrouped)
    if verbose and ungrouped and not include_ungrouped:
        logger.info(f"{len(ungrouped)} genome(s) without a group are excluded (use --include-ungrouped "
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
        summary[feature_type] = {"features": enrichment.height, **q,
                                 "lambdas": [round(value, 10) for value in q["lambdas"]]}
        if q["pi0"] is None and verbose:
            logger.warning(f"could not estimate pi0 for {feature_type}; q-values are NA")
        if verbose:
            logger.info(f"{feature_type}: {enrichment.height} features tested; "
                        f"wrote {paths[f'{feature_type}_enrichment']}")

    group_members = {group: sorted(genome for genome, member_of in assigned.items() if member_of == group)
                     for group in sorted(set(assigned.values()))}
    inputs = {"annotations": annotation_table, "groups": groups_file, "metadata": metadata_file,
              "metabolic_pathways": metabolic_pathways if "specialisation" in features else None,
              "kegg_modules": modules_table if "module" in features else None,
              "cazy_substrates": cazy_substrates_table if "cazy-substrate" in features else None,
              "kegg_hierarchy": _hierarchy_path(database_dir) if "pathway" in features else None}
    metadata = {
        "kolach_version": package_version(),
        "method": "Rao score test of a binomial GLM (presence ~ group); Storey q-values "
                  "(qvalue pi0est smoother, df=3), following anvi'o anvi-script-enrichment-stats",
        "citation": CITATION,
        "ko_column": ko_column, "genome_column": genome_column, "qlambda": qlambda,
        "include_ungrouped": include_ungrouped,
        **({"group_column": group_column} if group_column is not None else {}),
        "groups": group_members,
        "excluded_ungrouped_genomes": [] if include_ungrouped else ungrouped,
        "features": summary,
        "inputs": {name: _file_record(path) for name, path in inputs.items() if path is not None},
    }
    paths["metadata"] = out / "kolach_compare_metadata.json"
    paths["metadata"].write_text(json.dumps(metadata, indent=2) + "\n", encoding="utf-8")
    if verbose:
        logger.info(f"Please cite the enrichment method: {CITATION}")
    return paths
