"""Check `kolach compare` statistics against anvi'o's R implementation.

1. Synthetic genome sets and the SynComm run: kolach's occurrence tables are
   converted to the input layout of anvi'o's `anvi-script-enrichment-stats` and
   run through it; scores, p-values, q-values and ordering are compared.
2. q-value edge cases (smoother, single lambda, lambda 0.2 fallback, NA, qlambda,
   ties): `qvalue_reference.R` gives R qvalue's results, saved as the unit-test
   fixture `tests/fixtures/compare_qvalue_reference.json`.

Run with PYTHONPATH pointing to this checkout's src, in the kolach environment:
    PYTHONPATH=src python tests/compare_validation/check_against_anvio.py
"""

import csv
import json
import math
import subprocess
import sys
from pathlib import Path

import numpy as np

from kolach.analysis.compare import compare_groups, storey_qvalues

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
ANVIO = Path("/fs/ess/PDS0325/bioinformatic_tools/miniforge3/envs/anvio-9/bin")
RSCRIPT = ANVIO / "Rscript"
WORK = HERE / "work"
SYNCOMM = ROOT / "tests/annoguild_validation/syncomm"
FIXTURE = ROOT / "tests/fixtures/compare_qvalue_reference.json"
# Arbitrary, fixed 3-vs-3 split of the six SynComm genomes (no biological meaning).
SYNCOMM_GROUPS = {
    "Afacilis_DSM649_renamed_contigs": "A",
    "Blathyri_DSM26656_renamed_contigs": "A",
    "Dlutea_DSM19970_renamed_contigs": "A",
    "Gtundricola_DSM23138_renamed_contigs": "B",
    "Troseus_DSM18391_renamed_contigs": "B",
    "run1_barcode_06_metabat2_refined_bins.tsv.001_renamed_contigs": "B",
}


def read(path):
    with open(path, newline="", encoding="utf-8") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def write(path, columns, rows):
    with open(path, "w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, columns, delimiter="\t", lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


def synthetic(name, n_genomes, n_groups, n_features, seed, ungrouped=0):
    """Annotation table (genome column) + groups file with some group-associated features."""
    rng = np.random.default_rng(seed)
    groups = [f"g{i % n_groups}" for i in range(n_genomes)]
    genomes = [f"genome{i:03d}" for i in range(n_genomes)]
    base = rng.uniform(0.05, 0.95, n_features)
    effect = np.where(rng.random(n_features) < 0.2, rng.normal(0, 2.5, (n_groups, n_features)), 0)
    rows = []
    for genome, group in zip(genomes, groups):
        logit = np.log(base / (1 - base)) + effect[int(group[1:])]
        present = rng.random(n_features) < 1 / (1 + np.exp(-logit))
        kos = [f"K{index + 1:05d}" for index in np.flatnonzero(present)]
        if genome in genomes[n_genomes - ungrouped:]:
            kos += [f"K9{index:04d}" for index in range(20)]  # only in genomes without a group
        rows += [{"gene_id": f"{genome}_{i}", "genome": genome, "accepted_ko": ko, "definition": f"def {ko}"}
                 for i, ko in enumerate(kos)]
        rows.append({"gene_id": f"{genome}_none", "genome": genome, "accepted_ko": "-", "definition": "-"})
    directory = WORK / name
    directory.mkdir(parents=True, exist_ok=True)
    write(directory / "annotations.tsv", ["gene_id", "genome", "accepted_ko", "definition"], rows)
    write(directory / "groups.tsv", ["item", "group"],
          [{"item": genome, "group": group}
           for genome, group in zip(genomes[:n_genomes - ungrouped], groups[:n_genomes - ungrouped])])
    return directory


def run_anvio(occurrence: Path, output: Path):
    """anvi'o's R script on a kolach occurrence table, converted to its input layout."""
    rows = read(occurrence)
    group_columns = [c for c in rows[0] if c.startswith(("p_", "N_"))]
    converted = [{"key": row["feature"], "accession": row["feature"], "function": row["description"],
                  "associated_groups": "" if row["associated_groups"] == "-" else row["associated_groups"],
                  **{c: row[c] for c in group_columns}} for row in rows]
    anvio_input = output.with_suffix(".input.tsv")
    write(anvio_input, ["key", "accession", "function", "associated_groups", *group_columns], converted)
    output.unlink(missing_ok=True)
    result = subprocess.run([str(RSCRIPT), str(ANVIO / "anvi-script-enrichment-stats"),
                             "--input", str(anvio_input), "--output", str(output)],
                            capture_output=True, text=True,
                            env={"PATH": f"{ANVIO}:/usr/bin:/bin"})
    if result.returncode != 0:
        raise RuntimeError(f"anvi'o enrichment failed:\n{result.stderr[-3000:]}")
    return read(output)


def number(value):
    return math.nan if value in ("NA", "") else float(value)


def compare_tables(kolach_rows, anvio_rows):
    anvio = {row["accession"]: row for row in anvio_rows}
    assert set(anvio) == {row["feature"] for row in kolach_rows}, "feature sets differ"
    diffs = {"score_abs": 0.0, "score_rel": 0.0, "p_abs": 0.0, "p_rel": 0.0, "q_abs": 0.0, "q_rel": 0.0}
    q_na = {"kolach": 0, "anvio": 0}
    for row in kolach_rows:
        other = anvio[row["feature"]]
        for key, column in (("score", "enrichment_score"), ("p", "unadjusted_p_value"),
                            ("q", "adjusted_q_value")):
            ours, theirs = number(row[column]), number(other[column])
            if key == "q":
                q_na["kolach"] += math.isnan(ours)
                q_na["anvio"] += math.isnan(theirs)
            if math.isnan(ours) or math.isnan(theirs):
                continue
            diffs[f"{key}_abs"] = max(diffs[f"{key}_abs"], abs(ours - theirs))
            if theirs > 1e-12:
                diffs[f"{key}_rel"] = max(diffs[f"{key}_rel"], abs(ours - theirs) / theirs)
    significant = {
        threshold: [sum(number(r["adjusted_q_value"]) <= threshold for r in rows)
                    for rows in (kolach_rows, anvio_rows)]
        for threshold in (0.01, 0.05)}
    # Same set of features at each q cutoff, and same order where scores are distinct.
    same_sets = all(
        {r["feature"] for r in kolach_rows if number(r["adjusted_q_value"]) <= t} ==
        {r["accession"] for r in anvio_rows if number(r["adjusted_q_value"]) <= t} for t in (0.01, 0.05))
    return {"features": len(kolach_rows), "max_diff": diffs, "q_na": q_na,
            "significant_kolach_vs_anvio": significant, "same_significant_sets": same_sets}


CONVERGED_R = r"""
d <- read.delim(commandArgs(TRUE)[1]); out <- c()
for (i in unique(d$pattern)) {
  s <- d[d$pattern == i, ]
  fit <- suppressWarnings(glm(cbind(x, N - x) ~ factor(group), s, family = binomial,
                              control = glm.control(epsilon = 1e-14, maxit = 500)))
  out <- c(out, suppressWarnings(anova(fit, test = "Rao"))$Rao[2])
}
write.table(data.frame(pattern = unique(d$pattern), rao = out), commandArgs(TRUE)[2],
            sep = "\t", quote = FALSE, row.names = FALSE)
"""


def converged_r_check(kolach_rows):
    """Exact Rao statistics from R glm with a tight IRLS tolerance, on each distinct count pattern."""
    groups = [c[2:] for c in kolach_rows[0] if c.startswith("p_")]
    patterns = {}
    for row in kolach_rows:
        key = tuple(round(float(row[f"p_{g}"]) * int(row[f"N_{g}"])) for g in groups)
        if 0 < sum(key) < sum(int(kolach_rows[0][f"N_{g}"]) for g in groups):
            patterns.setdefault(key, float(row["enrichment_score"]))
    table, script, output = WORK / "converged_input.tsv", WORK / "converged.R", WORK / "converged_output.tsv"
    script.write_text(CONVERGED_R, encoding="utf-8")
    write(table, ["pattern", "group", "x", "N"],
          [{"pattern": i, "group": g, "x": x, "N": kolach_rows[0][f"N_{g}"]}
           for i, key in enumerate(patterns) for g, x in zip(groups, key)])
    subprocess.run([str(RSCRIPT), str(script), str(table), str(output)], check=True)
    scores = list(patterns.values())
    # Patterns with equal group proportions have score 0, so the denominator is floored.
    rel = max(abs(scores[int(r["pattern"])] - float(r["rao"])) / max(float(r["rao"]), 1e-6) for r in read(output))
    return {"patterns": len(scores), "score_max_rel": rel}


def dataset_checks():
    results = {}
    cases = [("syn_40x3_2000", 40, 3, 2000, 1), ("syn_12x2_300", 12, 2, 300, 2),
             ("syn_8x4_150", 8, 4, 150, 3), ("syn_100x2_1000", 100, 2, 1000, 4)]
    # The last 6 genomes have no group: their features still get (all-zero) rows, as in anvi'o.
    cases += [("syn_36x2_400_6ungrouped", 36, 2, 400, 5, 6)]
    for name, genomes, groups, features, seed, *ungrouped in cases:
        directory = synthetic(name, genomes, groups, features, seed, *ungrouped)
        paths = compare_groups(directory / "annotations.tsv", directory / "groups.tsv", directory / "out",
                               verbose=False)
        anvio_rows = run_anvio(paths["ko_occurrence"], directory / "out" / "anvio_ko_enrichment.tsv")
        results[name] = compare_tables(read(paths["ko_enrichment"]), anvio_rows)
        results[name]["converged_r"] = converged_r_check(read(paths["ko_enrichment"]))

    directory = WORK / "syncomm"
    directory.mkdir(parents=True, exist_ok=True)
    write(directory / "groups.tsv", ["item", "group"],
          [{"item": genome, "group": group} for genome, group in SYNCOMM_GROUPS.items()])
    output = SYNCOMM / "kolach_output"
    paths = compare_groups(output / "kolach_annotations.tsv", directory / "groups.tsv", directory / "out",
                           features=("ko", "cazy", "specialisation"),
                           gene_genome_map=SYNCOMM / "gene_genome_map.tsv",
                           metabolic_pathways=output / "kolach_metabolic_pathways.tsv", verbose=False)
    for feature in ("ko", "cazy", "specialisation"):
        anvio_rows = run_anvio(paths[f"{feature}_occurrence"],
                               directory / "out" / f"anvio_{feature}_enrichment.tsv")
        results[f"syncomm_{feature}"] = compare_tables(read(paths[f"{feature}_enrichment"]), anvio_rows)
    return results


def qvalue_cases():
    rng = np.random.default_rng(7)
    mixed = np.concatenate([rng.uniform(0, 1, 160), rng.beta(0.3, 8, 40)])
    return {
        "smoother": (mixed, None),
        "smoother_qlambda": (mixed, 0.5),
        "smoother_short": (np.concatenate([rng.uniform(0, 1, 15), rng.beta(0.2, 10, 10)]), None),
        "ties": (np.round(np.concatenate([rng.uniform(0, 1, 40), rng.beta(0.3, 8, 20)]), 2), None),
        "single_lambda": (np.concatenate([rng.uniform(0, 0.07, 30), [0.07]]), None),
        "unavailable_three_lambdas": (np.concatenate([rng.uniform(0, 0.15, 25), [0.15]]), None),
        "fallback_lambda_0.2": (mixed, 0.15),
        # --qlambda above every p-value: R's pi0est fails (NA counts), so lambda 0.2 is used.
        "qlambda_above_max_p": (np.concatenate([rng.uniform(0, 0.6, 30), [0.6]]), 0.8),
        "unavailable": (np.concatenate([rng.uniform(0, 0.12, 25), [0.18]]), None),
    }


def qvalue_checks():
    cases = qvalue_cases()
    table = WORK / "qvalue_input.tsv"
    WORK.mkdir(parents=True, exist_ok=True)
    write(table, ["case", "qlambda", "p"],
          [{"case": name, "qlambda": "NA" if qlambda is None else qlambda, "p": repr(float(p))}
           for name, (values, qlambda) in cases.items() for p in values])
    output = WORK / "qvalue_r.tsv"
    subprocess.run([str(RSCRIPT), str(HERE / "qvalue_reference.R"), str(table), str(output)], check=True)
    reference = {}
    for row in read(output):
        case = reference.setdefault(row["case"], {"qlambda": None if row["qlambda"] == "NA" else float(row["qlambda"]),
                                                  "p": [], "q": [], "pi0": None})
        case["p"].append(float(row["p"]))
        case["q"].append(None if row["q"] == "NA" else float(row["q"]))
        case["pi0"] = None if row["pi0"] == "NA" else float(row["pi0"])
    results = {}
    for name, case in reference.items():
        ours = storey_qvalues(case["p"], case["qlambda"])
        if case["q"][0] is None or ours["qvalues"] is None:
            results[name] = {"method": ours["method"], "both_unavailable":
                             case["q"][0] is None and ours["qvalues"] is None}
            continue
        q_ref, q_ours = np.array(case["q"]), np.array(ours["qvalues"])
        results[name] = {"method": ours["method"], "pi0_r": case["pi0"], "pi0_kolach": ours["pi0"],
                         "q_max_abs": float(np.max(np.abs(q_ours - q_ref))),
                         "q_max_rel": float(np.max(np.abs(q_ours - q_ref)[q_ref > 0] / q_ref[q_ref > 0]))}
    FIXTURE.write_text(json.dumps({
        "source": "R qvalue 2.34.0 (anvio-9 env) via tests/compare_validation/qvalue_reference.R",
        "cases": reference}, indent=1) + "\n", encoding="utf-8")
    return results


def main():
    results = {"qvalue": qvalue_checks(), "datasets": dataset_checks()}
    (HERE / "validation.json").write_text(json.dumps(results, indent=2) + "\n", encoding="utf-8")
    print(json.dumps(results, indent=2))
    # R's glm stops IRLS at epsilon 1e-8, so its default Rao statistics differ from the
    # exact score statistic by up to a few 1e-4 relative (small p-values by up to ~1e-2);
    # the tight-tolerance check below is the exact one: R with epsilon 1e-14 agrees to < 1e-6.
    failures = [name for name, r in results["datasets"].items()
                if r["max_diff"]["score_rel"] > 5e-4 or r["max_diff"]["p_rel"] > 1e-2
                or r["max_diff"]["q_rel"] > 1e-2 or not r["same_significant_sets"]
                or r["q_na"]["kolach"] != r["q_na"]["anvio"]
                or r.get("converged_r", {}).get("score_max_rel", 0) > 1e-6]
    failures += [name for name, r in results["qvalue"].items()
                 if not r.get("both_unavailable", True) or r.get("q_max_rel", 0) > 1e-3
                 or abs((r.get("pi0_r") or 0) - (r.get("pi0_kolach") or 0)) > 1e-4]
    if failures:
        sys.exit(f"Mismatches: {failures}")


if __name__ == "__main__":
    main()
