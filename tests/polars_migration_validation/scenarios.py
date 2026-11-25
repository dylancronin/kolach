"""Parity scenarios, run once against each implementation's source tree.

    PYTHONPATH=<src> python scenarios.py <scenario> <output directory>

Each scenario writes Kolach's output files into the output directory and a
`returns.json` describing what the public functions returned or raised. Only
APIs present at the branch point are called, so both implementations run the
same code here (copied unchanged from tests/pandas_migration_validation). Inputs are the SynComm tables, the fixtures from fixtures.py
and small hand-written edge cases.
"""

import contextlib
import csv
import hashlib
import io
import json
from pathlib import Path
import shutil
import sys
import types
from unittest import mock

from common import KEGG_DB, ROOT, SYNCOMM, SYNCOMM_OUT, normalise, ordered, verify_source
from fixtures import prepare

SCENARIOS = {}


def scenario(function):
    SCENARIOS[function.__name__] = function
    return function


def attempt(function, *args, **kwargs):
    """{'ok': normalised result} or {'error': [exception type, message]}."""
    try:
        with contextlib.redirect_stdout(io.StringIO()):
            return {"ok": normalise(function(*args, **kwargs))}
    except Exception as error:  # the type and message are what is compared
        return {"error": [type(error).__name__, str(error)]}


def digest(value):
    text = json.dumps(normalise(value), sort_keys=True)
    return {"sha256": hashlib.sha256(text.encode()).hexdigest(), "length": len(text)}


def write(path: Path, text: str, encoding="utf-8") -> Path:
    path.parent.mkdir(parents=True, exist_ok=True)
    with open(path, "w", encoding=encoding, newline="") as handle:
        handle.write(text)
    return path


def shared_inputs(out: Path) -> Path:
    """Input files both implementations read (same path, so metadata records the same input)."""
    return out.parent / "inputs"


def tsv(*rows) -> str:
    return "".join("\t".join(row) + "\n" for row in rows)


# ---------------------------------------------------------------------------
# Tables
# ---------------------------------------------------------------------------

READER_PROBES = {
    "literal_strings": "gene_id\tflag\tvalue\n001\tFalse\tNA\nNone\tTrue\t\n",
    "bom": "﻿gene_id\tvalue\n001\tNA\n",
    "duplicate_header": "gene_id\tgene_id\n001\t002\n",
    "empty_header_name": "gene_id\t\tvalue\n001\tx\ty\n",
    "short_row": "gene_id\tvalue\n001\n",
    "extra_field": "gene_id\tvalue\n001\tNA\textra\n",
    "empty_file": "",
    "blank_only": "\n\n",
    "header_only": "gene_id\tvalue\n",
    "header_only_no_newline": "gene_id\tvalue",
    "blank_lines": "\n\ngene_id\tvalue\n\n001\ta\n\n\n002\tb\n\n",
    "whitespace_line_two_columns": "gene_id\tvalue\n   \n001\ta\n",
    "whitespace_line_one_column": "gene_id\n   \n001\n",
    "quoted_tab": 'gene_id\tvalue\n001\t"a\tb"\n',
    "quoted_newline": 'gene_id\tvalue\n001\t"a\nb"\n002\tc\n',
    "quoted_quote": 'gene_id\tvalue\n001\t"a""b"\n',
    "mid_field_quote": 'gene_id\tvalue\n001\ta"b\n',
    "unterminated_quote": 'gene_id\tvalue\n001\t"a\tb\n',
    "crlf": "gene_id\tvalue\r\n001\ta\r\n",
    "cr_only": "gene_id\tvalue\r001\ta\r",
    "tab_only_row": "gene_id\tvalue\n\t\n",
    "quoted_empty_one_column": 'gene_id\n""\n001\n',
    "spaces_kept": "gene_id\tvalue\n 001 \t  a  \n",
    "unicode": "gene_id\tvalue\ngène\tαβγ\n",
    "numbers_kept": "gene_id\tvalue\n1e5\t0001\n-0\t1.50\n",
}


@scenario
def read_tsv_probes(out):
    from kolach.metabolism.evaluate import read_tsv

    return {name: attempt(read_tsv, write(shared_inputs(out) / f"{name}.tsv", text))
            for name, text in READER_PROBES.items()}


# ---------------------------------------------------------------------------
# Comparison across genome groups
# ---------------------------------------------------------------------------

def _compare_inputs():
    fixtures = prepare()
    data = fixtures["datasets"]["syncomm"]
    return fixtures, data


@scenario
def compare_public(out):
    from kolach import compare

    fixtures, data = _compare_inputs()
    gene_map = fixtures["gene_genome_map"]
    result = {"groups": attempt(compare.read_groups, data["groups"])}
    for label, options in {
        "map_all": dict(features=("ko", "pathway", "cazy", "specialisation"), gene_genome_map=gene_map,
                        database_dir=KEGG_DB, metabolic_pathways=data["metabolic_pathways"]),
        "column_ko": dict(features=("ko",)),
        "column_genome_name": dict(features=("ko", "cazy"), genome_column="genome"),
        "alternative_kos": dict(features=("ko", "pathway"), ko_column="alternative_kos", database_dir=KEGG_DB),
    }.items():
        try:
            with contextlib.redirect_stdout(io.StringIO()):
                features = compare.read_genome_features(data["annotations"], **options)
        except Exception as error:
            result[label] = {"error": [type(error).__name__, str(error)]}
            continue
        groups = compare.read_groups(data["groups"])
        genomes = list(next(iter(features.values())))
        record = {"features": digest(features), "genome_order": genomes,
                  "feature_counts": {kind: sum(map(len, found.values())) for kind, found in features.items()}}
        for include in (False, True):
            assigned, ungrouped = compare.assign_groups(genomes, groups, include)
            record[f"assigned_{include}"] = [normalise(assigned), ordered(assigned), ungrouped]
            for kind, by_genome in features.items():
                names, rows = compare.occurrence_rows(by_genome, assigned)
                record[f"{kind}_occurrence_{include}"] = {"groups": names, "rows": digest(rows),
                                                         "features": [row["feature"] for row in rows]}
                enriched = attempt(compare.enrichment_rows, rows)
                record[f"{kind}_enrichment_{include}"] = digest(enriched)
                record[f"{kind}_enrichment_order_{include}"] = [
                    row["feature"] for row in compare.enrichment_rows(rows)[0]] if "ok" in enriched else enriched
        result[label] = record
    return result


@scenario
def compare_runs(out):
    from kolach import compare

    fixtures, data = _compare_inputs()
    gene_map = fixtures["gene_genome_map"]
    runs = {
        "all_features": dict(features=("ko", "pathway", "cazy", "specialisation"), gene_genome_map=gene_map,
                             database_dir=KEGG_DB, metabolic_pathways=data["metabolic_pathways"]),
        "include_ungrouped": dict(features=("ko", "cazy"), genome_column="genome", include_ungrouped=True),
        "qlambda": dict(features=("ko",), qlambda=0.5),
        "alternative_kos": dict(features=("ko", "pathway"), ko_column="alternative_kos", database_dir=KEGG_DB),
    }
    return {label: attempt(compare.compare_groups, data["annotations"], data["groups"], out / label, **options)
            for label, options in runs.items()}


EDGE_ANNOTATIONS = tsv(
    ["gene_id", "genome", "accepted_ko", "alternative_kos", "definition", "dbcan_id"],
    ["001", "NA", "K00001", "K00002,K00002", "-", "GH13"],
    ["002", "NA", " K00001 ", "K00003;K00002", "first", "GH13;CBM48"],
    ["003", "NA", "K00001", "-", "second", " GH5 ; GT2 "],
    ["004", "None", "-", "K000011", "", "-"],
    ["005", "None", "K00002", "None", "  ", ""],
    ["006", "empty", "-", "-", "-", "-"],
    ["007", "only_ungrouped", "K09999", "K09999", "ungrouped only", "PL1"],
    ["001", "False", "K000011", "nan", "six digit", "GH13"],
    ["008", "False", "K00002", "K00001 K00004", "late", "GH13"],
    ["009", "NA", "K00002", "", "", "CBM48"],
)
EDGE_GROUPS = tsv(["genome", "group"], ["NA", "A"], [" None ", " B "], ["empty", "B"], ["False", "A"])


@scenario
def compare_edge(out):
    from kolach import compare

    annotations = write(shared_inputs(out) / "annotations.tsv", EDGE_ANNOTATIONS)
    groups = write(shared_inputs(out) / "groups.tsv", EDGE_GROUPS)
    gene_map = write(shared_inputs(out) / "map.tsv", tsv(["gene_id", "genome"], *[
        [f"{index:03d}", genome] for index, genome in
        enumerate(["NA", "NA", "NA", "None", "None", "empty", "only_ungrouped", "NA", "NA"], 1)]))
    full_map = write(shared_inputs(out) / "map_full.tsv", (shared_inputs(out) / "map.tsv").read_text() + "010\tFalse\n")
    annotations_unique = write(shared_inputs(out) / "annotations_unique.tsv",
                               EDGE_ANNOTATIONS.replace("001\tFalse\tK000011", "010\tFalse\tK000011"))
    calls = write(shared_inputs(out) / "calls.tsv", tsv(
        ["genome", "pathway", "called", "extra"], ["NA", "p1", "True", "x"], ["NA", "p2", "1", ""],
        ["None", "p1", " false ", ""], ["empty", "p3", "nan", ""], ["False", "p1", "TRUE", ""],
        ["False", "p2", "0", ""], ["only_ungrouped", "p1", "True", ""], ["NA", "p1", "true", ""],
        ["unknown_genome", "p9", "maybe", ""]))
    result = {}
    for label, options in {
        "column": dict(features=("ko", "cazy", "specialisation"), metabolic_pathways=calls),
        "alternatives": dict(features=("ko",), ko_column="alternative_kos"),
        "include": dict(features=("ko", "cazy"), include_ungrouped=True),
        "map": dict(features=("ko",), gene_genome_map=gene_map, table=annotations_unique),
        "map_full": dict(features=("ko",), gene_genome_map=full_map, table=annotations_unique),
    }.items():
        table = options.pop("table", annotations)
        result[label] = {
            "features": attempt(compare.read_genome_features, table, **{
                key: value for key, value in options.items() if key != "include_ungrouped"}),
            "run": attempt(compare.compare_groups, table, groups, out / label, **options),
        }
        result[label]["genome_order"] = attempt(lambda: list(next(iter(compare.read_genome_features(table, **{
            key: value for key, value in options.items() if key != "include_ungrouped"}).values()))))
    result["groups"] = attempt(compare.read_groups, groups)
    return result


@scenario
def compare_errors(out):
    from kolach import compare

    inputs = shared_inputs(out)
    good_groups = write(inputs / "groups.tsv", tsv(["genome", "group"], ["g1", "A"], ["g2", "B"]))
    base = ["gene_id", "genome", "accepted_ko", "alternative_kos", "definition", "dbcan_id"]
    cases = {
        "missing_gene": [base, ["a", "g1", "K00001", "-", "-", "-"], ["", "g2", "K00002", "-", "-", "-"]],
        "missing_genome": [base, ["a", "g1", "K00001", "-", "-", "-"], ["b", "", "K00002", "-", "-", "-"]],
        "duplicate_pair": [base, ["a", "g1", "K00001", "-", "-", "-"], ["a", "g1", "K00002", "-", "-", "-"]],
        "bad_ko": [base, ["a", "g1", "K0001", "-", "-", "-"], ["b", "g2", "K00002", "-", "-", "-"]],
        "multiple_accepted": [base, ["a", "g1", "K00001,K00002", "-", "-", "-"], ["b", "g2", "K1", "-", "-", "-"]],
        "repeated_token": [base, ["a", "g1", "K00001,K00001", "-", "-", "-"], ["b", "g2", "K00002", "-", "-", "-"]],
        "bad_cazy_first": [base, ["a", "g1", "K00001", "-", "-", "GH1;;GH2"], ["b", "g2", "K0002", "-", "-", "-"]],
        "bad_ko_first": [base, ["a", "g1", "bad", "-", "-", "-"], ["b", "g2", "K00002", "-", "-", "GH1;"]],
        "missing_then_duplicate": [base, ["a", "g1", "K00001", "-", "-", "-"], ["a", "g1", "K00001", "-", "-", "-"],
                                   ["", "g2", "K00001", "-", "-", "-"]],
        "one_feature": [base, ["a", "g1", "K00001", "-", "-", "-"], ["b", "g2", "K00001", "-", "-", "-"]],
        "short_row": [base, ["a", "g1", "K00001"]],
        "no_gene_column": [["genome", "accepted_ko"], ["g1", "K00001"]],
        "no_ko_column": [["gene_id", "genome"], ["a", "g1"]],
    }
    result = {}
    for name, rows in cases.items():
        table = write(inputs / f"{name}.tsv", tsv(*rows))
        result[name] = {
            "features": attempt(compare.read_genome_features, table, features=("ko", "cazy")),
            "alternatives": attempt(compare.read_genome_features, table, features=("ko",), ko_column="alternative_kos"),
            "run": attempt(compare.compare_groups, table, good_groups, out / name, features=("ko",)),
        }
    table = write(inputs / "valid.tsv", tsv(*cases["missing_gene"][:2], ["b", "g2", "K00002", "-", "-", "-"],
                                            ["c", "g3", "K00003", "-", "-", "-"]))
    group_cases = {
        "group_empty_name": tsv(["genome", "group"], ["g1", "A"], [" ", "B"]),
        "group_duplicate": tsv(["genome", "group"], ["g1", "A"], [" g1", "B"]),
        "group_first_column": tsv(["group", "genome"], ["A", "g1"]),
        "group_no_rows": tsv(["genome", "group"]),
        "group_unknown_genome": tsv(["genome", "group"], ["g1", "A"], ["g9", "B"]),
        "group_one_group": tsv(["genome", "group"], ["g1", "A"], ["g2", "A"]),
        "group_reserved": tsv(["genome", "group"], ["g1", "UNGROUPED"], ["g2", "A"]),
    }
    for name, text in group_cases.items():
        groups = write(inputs / f"{name}.tsv", text)
        result[name] = {"read": attempt(compare.read_groups, groups),
                        "run": attempt(compare.compare_groups, table, groups, out / name, features=("ko",)),
                        "run_include": attempt(compare.compare_groups, table, groups, out / f"{name}_inc",
                                               features=("ko",), include_ungrouped=True)}
    map_cases = {
        "map_missing_gene": tsv(["gene_id", "genome"], ["a", "g1"], ["b", "g2"]),
        "map_empty": tsv(["gene_id", "genome"], ["a", "g1"], ["b", " "]),
        "map_duplicate": tsv(["gene_id", "genome"], ["a", "g1"], [" a ", "g2"]),
        "map_columns": tsv(["gene", "genome"], ["a", "g1"]),
        "map_extra_genome": tsv(["gene_id", "genome"], ["a", "g1"], ["b", "g2"], ["c", "g3"], ["z", "g4"]),
    }
    for name, text in map_cases.items():
        gene_map = write(inputs / f"{name}.tsv", text)
        result[name] = attempt(compare.read_genome_features, table, gene_genome_map=gene_map)
    result["map_and_column"] = attempt(compare.read_genome_features, table, gene_genome_map=gene_map,
                                       genome_column="genome")
    result["unknown_feature"] = attempt(compare.read_genome_features, table, features=("nope",))
    result["no_metabolic_table"] = attempt(compare.read_genome_features, table, features=("specialisation",))
    calls = write(inputs / "calls_missing.tsv", tsv(["genome", "pathway", "called"], ["g1", "p", "True"]))
    result["unassessed_genome"] = attempt(compare.read_genome_features, table, features=("specialisation",),
                                          metabolic_pathways=calls)
    calls = write(inputs / "calls_bad.tsv", tsv(["genome", "pathway", "called"], ["g1", "p", "True"],
                                                ["g2", "p", "maybe"], ["g3", "p", "perhaps"]))
    result["bad_call"] = attempt(compare.read_genome_features, table, features=("specialisation",),
                                 metabolic_pathways=calls)
    calls = write(inputs / "calls_columns.tsv", tsv(["genome", "pathway"], ["g1", "p"]))
    result["call_columns"] = attempt(compare.read_genome_features, table, features=("specialisation",),
                                     metabolic_pathways=calls)
    no_dbcan = write(inputs / "no_dbcan.tsv", tsv(["gene_id", "genome", "accepted_ko"], ["a", "g1", "K00001"]))
    result["no_dbcan"] = attempt(compare.read_genome_features, no_dbcan, features=("cazy",))
    result["qlambda"] = attempt(compare.compare_groups, table, good_groups, out / "q", qlambda=0.01)
    result["qlambda_high"] = attempt(compare.compare_groups, table, good_groups, out / "q2", qlambda=0.99)
    return result


# ---------------------------------------------------------------------------
# Integration
# ---------------------------------------------------------------------------

def _integration_inputs():
    return dict(protein_fasta=SYNCOMM / "proteins.faa", kofam_tsv=SYNCOMM_OUT / "kofam_annotations.tsv",
                deepkoala_tsv=SYNCOMM_OUT / "deepkoala_annotations.tsv",
                eggnog_tsv=SYNCOMM_OUT / "eggnog_annotations.tsv")


def _frame_summary(frame):
    return {"result": digest(frame), "evidence": digest(frame.attrs.get("evidence")),
            "shape": list(frame.shape), "evidence_shape": list(frame.attrs["evidence"].shape),
            "dtypes": [str(d) for d in frame.dtypes],
            "evidence_dtypes": [str(d) for d in frame.attrs["evidence"].dtypes]}


@scenario
def integrate_syncomm(out):
    from kolach import integrate

    result = {}
    runs = {
        "three_tools": dict(**_integration_inputs(), database_dir=KEGG_DB),
        "with_dbcan": dict(**_integration_inputs(), database_dir=KEGG_DB, dbcan_tsv=SYNCOMM_OUT / "dbcan_overview.tsv",
                           dbcan_evidence_tsv=SYNCOMM_OUT / "kolach_evidence.tsv"),
        "priority": dict(**_integration_inputs(), conflict_strategy="priority", eggnog_filter_multi="none"),
        "examples": dict(kofam_tsv=ROOT / "examples" / "kofam_annotations.tsv",
                         deepkoala_tsv=ROOT / "examples" / "deepkoala_annotations.tsv",
                         eggnog_tsv=ROOT / "examples" / "eggnog_annotations.tsv"),
    }
    for label, options in runs.items():
        try:
            frame = integrate.integrate_annotations(output_tsv=out / label / "kolach_annotations.tsv", **options)
            result[label] = _frame_summary(frame)
        except Exception as error:
            result[label] = {"error": [type(error).__name__, str(error)]}
    inputs = _integration_inputs()
    result["kofam_records"] = digest(integrate.extract_kofam_records(inputs["kofam_tsv"]))
    result["kofam_records_relaxed"] = digest(integrate.extract_kofam_records(inputs["kofam_tsv"], 0.5, 1e-3))
    result["deepkoala_records"] = digest(integrate.extract_deepkoala_records(inputs["deepkoala_tsv"]))
    result["eggnog_records"] = digest(integrate.extract_eggnog_records(inputs["eggnog_tsv"]))
    result["eggnog_table"] = digest(integrate.read_eggnog_tsv(inputs["eggnog_tsv"]))
    return result


INTEGRATION_EDGE = {
    "kofam": tsv(
        ["gene_id", "ko", "assignment", "score_type", "threshold", "bit_score", "e_value", "domain_bit_score",
         "domain_e_value", "definition"],
        ["g1", "K00001", "threshold", "full", "100", "150", "1e-50", "140", "1e-40", "alcohol dehydrogenase"],
        ["g1", "K00001", "", "FULL ", "100", "150", "1e-60", "", "", "dup tie"],
        ["g1", "K00002", "rescued", "domain", "100", "80", "1e-10", "79.5", "2e-10", "rescue"],
        ["g2", "K00003", "", "domain", "50", "inf", "0", "-0.0", "1e-300", ""],
        [" g3 ", "K00004", "Below", "full", "nan", "12", "1e-3", "1", "1", "-"],
        ["g4", "K00005", "", "", "10", "20", "1e-5", "20", "1e-5", "no type"],
        ["g4", "K0005", "", "full", "10", "20", "1e-5", "20", "1e-5", "bad ko"],
        ["g5", "K00006", "*", "full", "12345678901234567890", "1.5e300", "5e-324", "1e16", "1e-16", "big"],
        ["g6", "K00007", "none", "domain", "7", "7", "1", "7", "1", "equal"],
        ["g6", "K00008", "", "domain", "7", "7", "1", "6.999999999999999", "1", "just below"],
    ),
    "kofam_ints": tsv(["gene_id", "ko", "threshold", "bit_score", "score_type"],
                      ["g1", "K00001", "100", "150", "full"], ["g2", "K00002", "100", "50", "full"]),
    "deepkoala": tsv(
        ["#name", "predict_label", "probability", "threshold", "annotate"],
        ["g1", "K00001", "0.9", "0.5", ""], ["g1", "K00001", "0.95", "0.5", ""], ["g2", "K00002,K00003", "0.2", "0.5", "*"],
        ["g3", "K00004", "", "0.5", ""], ["g4", "-", "0.9", "0.5", ""], ["g5", "K00005|K00006", "0.5", "0.5", " * "],
        ["g6", "K00007/K00008", "0.1", "nan", ""]),
    "deepkoala_simple": tsv(["name", "predict_label"], ["g1", "K00001"], ["g2", "K00002 K00003"], ["g3", ""]),
    "eggnog": "## emapper\n# comment\n" + tsv(
        ["#query", "seed_ortholog", "evalue", "score", "KEGG_ko"],
        ["g1", "s", "1e-30", "200", "ko:K00001,ko:K00002"], ["g1", "s", "1e-40", "200", "ko:K00001"],
        ["g2", "s", "1e-3", "300", "ko:K00003"], ["g3", "s", "", "300", "ko:K00004"],
        ["g4", "s", "1e-30", "60", "-"], ["g5", "s", "0", "60.0", "ko:K00005,ko:K00005"]) + "## end\n",
}


@scenario
def integrate_edge(out):
    from kolach import integrate

    paths = {name: write(shared_inputs(out) / f"{name}.tsv", text) for name, text in INTEGRATION_EDGE.items()}
    result = {
        "kofam": attempt(integrate.extract_kofam_records, paths["kofam"]),
        "kofam_ints": attempt(integrate.extract_kofam_records, paths["kofam_ints"]),
        "deepkoala": attempt(integrate.extract_deepkoala_records, paths["deepkoala"]),
        "deepkoala_simple": attempt(integrate.extract_deepkoala_records, paths["deepkoala_simple"]),
        "eggnog": attempt(integrate.extract_eggnog_records, paths["eggnog"]),
        "eggnog_table": attempt(integrate.read_eggnog_tsv, paths["eggnog"]),
    }
    for label, options in {
        "all": dict(kofam_tsv=paths["kofam"], deepkoala_tsv=paths["deepkoala"], eggnog_tsv=paths["eggnog"]),
        "ints": dict(kofam_tsv=paths["kofam_ints"], deepkoala_tsv=paths["deepkoala_simple"]),
        "eggnog_only": dict(eggnog_tsv=paths["eggnog"], eggnog_min_bitscore=100),
    }.items():
        result[label] = attempt(integrate.integrate_annotations, output_tsv=out / label / "summary.tsv", **options)
    return result


@scenario
def subnormal_flush_to_zero(out):
    """Integration and comparison after pyhmmer has enabled flush-to-zero, as in one Snakemake process."""
    import pyhmmer  # noqa: F401  (imported for its floating-point mode)
    from kolach import compare, integrate

    eggnog = write(shared_inputs(out) / "eggnog_subnormal.tsv", tsv(
        ["#query", "evalue", "score", "KEGG_ko"], ["g1", "1e-310", "200", "ko:K00001"],
        ["g2", "5e-324", "1e-320", "ko:K00002"], ["g3", "2.2250738585072014e-308", "61", "ko:K00003"]))
    kofam = write(shared_inputs(out) / "kofam_subnormal.tsv", tsv(
        ["gene_id", "ko", "threshold", "bit_score", "e_value", "score_type"],
        ["g1", "K00001", "1e-315", "100", "4e-320", "full"]))
    result = {"integrate": attempt(integrate.integrate_annotations, kofam_tsv=kofam, eggnog_tsv=eggnog,
                                   output_tsv=out / "integrate" / "summary.tsv")}
    annotations = write(shared_inputs(out) / "compare.tsv", tsv(
        ["gene_id", "genome", "accepted_ko"], *[[f"{genome}_{i}", genome, f"K{i % 7:05d}" if i % 3 else "-"]
                                                for genome in ("a", "b", "c", "d") for i in range(30)]))
    groups = write(shared_inputs(out) / "groups.tsv", tsv(["genome", "group"], ["a", "A"], ["b", "A"], ["c", "B"],
                                                          ["d", "B"]))
    result["compare"] = attempt(compare.compare_groups, annotations, groups, out / "compare")
    return result


# ---------------------------------------------------------------------------
# Metabolism
# ---------------------------------------------------------------------------

@scenario
def specialise_syncomm(out):
    from kolach.metabolism import cazy, specialise

    fixtures = prepare()
    annotations = SYNCOMM_OUT / "kolach_annotations.tsv"
    markers = SYNCOMM_OUT / "kolach_graftm_markers.tsv"
    gene_map = Path(fixtures["gene_genome_map"])
    with_genome = Path(fixtures["datasets"]["syncomm"]["annotations"])
    result = {
        "full": attempt(specialise.specialise, annotations, out / "full", gene_genome_map=gene_map,
                        markers=markers, cazy_from_dbcan=True),
        "column": attempt(specialise.specialise, with_genome, out / "column", genome_column="genome"),
        "genome_id": attempt(specialise.specialise, annotations, out / "genome_id", genome_id="community",
                             cazy_from_dbcan=True),
        "product": attempt(specialise.specialise, annotations, out / "product", gene_genome_map=gene_map,
                           product_table=SYNCOMM_OUT / "kolach_product_refined.tsv"),
        "cazy_product": attempt(specialise.specialise, annotations, out / "cazy_product", gene_genome_map=gene_map,
                                cazy_product=SYNCOMM_OUT / "kolach_product_refined.tsv"),
    }
    genomes = specialise.read_annotations(annotations, gene_genome_map=gene_map)
    result["annotations"] = digest(genomes)
    result["genome_order"] = list(genomes)
    result["gene_order"] = digest({genome: list(genes) for genome, genes in genomes.items()})
    result["marker_summary"] = attempt(specialise.marker_summary, markers, genomes)
    specialise.add_markers(genomes, markers)
    result["with_markers"] = digest(genomes)
    gene_genomes = {gene: genome for genome, genes in genomes.items() for gene in genes}
    result["gene_pairs"] = digest(cazy.read_gene_pairs(annotations, gene_genomes, genomes))
    result["product_table"] = attempt(specialise.read_product, SYNCOMM_OUT / "kolach_product_refined.tsv")
    return result


@scenario
def specialise_edge(out):
    from kolach.metabolism import cazy, specialise

    inputs = shared_inputs(out)
    header = ["gene_id", "genome", "accepted_ko", "dbcan_family_ec"]
    tables = {
        "valid": [header, ["001", "NA", "K10944", "GH13;EC:3.2.1.1"], ["002", "NA", "K00370", "-"],
                  ["003", "None", "-", "gh5;3.2.1.4|GH13;EC:3.2.1.1"], ["004", "None", "K003700", ""]],
        "missing_genome": [header, ["001", "NA", "K10944", "-"], ["002", "", "K00001", "-"]],
        "duplicate": [header, ["001", "NA", "K10944", "-"], ["001", "NA", "K00001", "-"]],
        "bad_ko": [header, ["001", "NA", "K1094", "-"], ["002", "NA", "K00001,K00002", "-"]],
        "multiple": [header, ["001", "NA", "K10944,K00001", "-"], ["002", "NA", "K1", "-"]],
        "bad_pair": [header, ["001", "NA", "K10944", "GH13;EC:x"], ["002", "NA", "K00001", "-"]],
        "no_gene": [["genome", "accepted_ko"], ["NA", "K00001"]],
    }
    paths = {name: write(inputs / f"{name}.tsv", tsv(*rows)) for name, rows in tables.items()}
    markers = {
        "refined": tsv(["gene_id", "feature", "status", "gate_ko", "gate_source", "genome"],
                       ["001", "pmoA", "refined", "K10944", "accepted", ""],
                       ["002", "marker:narG", "refined", "K00370", "alternative", "NA"],
                       ["003", "x", "unresolved", "K16157", "accepted", ""],
                       ["004", "x", "not_placed", "K00370", "", "None"],
                       ["001", "x", "superseded", "K10944", "accepted", ""]),
        "excluded": tsv(["gene_id", "feature", "status", "gate_ko"], ["001", "x", "excluded", "K10944"]),
        "excluded_no_gate": tsv(["gene_id", "feature", "status"], ["001", "x", "excluded"]),
        "unknown_gene": tsv(["gene_id", "feature"], ["999", "pmoA"]),
        "unknown_marker": tsv(["gene_id", "feature"], ["001", "nope"]),
        "conflict": tsv(["gene_id", "feature"], ["001", "pmoA"], ["001", "amoA"]),
        "no_status": tsv(["gene_id", "feature"], ["001", "K109440"]),
    }
    result = {}
    for name, path in paths.items():
        result[name] = {
            "column": attempt(specialise.read_annotations, path, genome_column="genome"),
            "id": attempt(specialise.read_annotations, path, genome_id="x"),
            "run": attempt(specialise.specialise, path, out / name, genome_column="genome", cazy_from_dbcan=True),
        }
    for name, text in markers.items():
        path = write(inputs / f"markers_{name}.tsv", text)
        genomes = specialise.read_annotations(paths["valid"], genome_column="genome")
        result[f"markers_{name}"] = {
            "summary": attempt(specialise.marker_summary, path, genomes),
            "add": attempt(lambda: (specialise.add_markers(genomes, path), genomes)[1]),
            "run": attempt(specialise.specialise, paths["valid"], out / f"m_{name}", genome_column="genome",
                           markers=path),
        }
    gene_map = write(inputs / "map.tsv", tsv(["gene_id", "genome"], ["001", "B"], ["002", "A"], ["009", "C"]))
    result["map"] = attempt(specialise.read_annotations, paths["valid"], gene_genome_map=gene_map)
    bad_map = write(inputs / "bad_map.tsv", tsv(["gene_id", "genome"], ["001", "B"], ["001", "A"]))
    result["bad_map"] = attempt(specialise.read_annotations, paths["valid"], gene_genome_map=bad_map)
    for name, text in {
        "ok": tsv(["#genome", "p1", "CAZy-x"], ["NA", "True", "0"], ["None", " false", "1"]),
        "bad_value": tsv(["genome", "p1", "p2"], ["NA", "True", "maybe"], ["None", "x", "1"]),
        "duplicate": tsv(["genome", "p1"], ["NA", "True"], ["NA", "x"]),
        "no_genome": tsv(["name", "p1"], ["NA", "True"]),
        "only_genome": tsv(["genome"], ["NA"], ["None"]),
    }.items():
        result[f"product_{name}"] = attempt(specialise.read_product, write(inputs / f"product_{name}.tsv", text))
    genomes = specialise.read_annotations(paths["valid"], genome_column="genome")
    gene_genomes = {gene: genome for genome, genes in genomes.items() for gene in genes}
    result["pairs"] = attempt(cazy.read_gene_pairs, paths["valid"], gene_genomes, ["extra"])
    result["pairs_missing"] = attempt(cazy.read_gene_pairs, paths["valid"], {"001": "NA"})
    result["pairs_bad"] = attempt(cazy.read_gene_pairs, paths["bad_pair"], gene_genomes)
    return result


@scenario
def pathways_syncomm(out):
    from kolach import pathways

    result = {}
    for label, column in {"accepted": "accepted_ko", "alternative": "alternative_kos"}.items():
        frame = pathways.annotate_pathways(SYNCOMM_OUT / "kolach_annotations.tsv", out / f"{label}.tsv",
                                           KEGG_DB, ko_col=column, verbose=False)
        result[label] = digest(frame)
    edge = write(shared_inputs(out) / "edge.tsv", tsv(
        ["gene_id", "accepted_ko", "pathway", "definition", "other"],
        ["NA", "K00844", "old", "x", "None"], ["001", "None", "old", "", "nan"],
        ["002", "K00844,K00001 K99999", "", "-", ""], ["003", " ", "", "", ""], ["004", "ko:K00001", "", "", "NA"]))
    result["edge"] = attempt(pathways.annotate_pathways, edge, out / "edge_out.tsv", KEGG_DB, verbose=False)
    result["edge_other_column"] = attempt(pathways.annotate_pathways, edge, out / "edge_other.tsv", KEGG_DB,
                                          ko_col="other", verbose=False)
    return result


# ---------------------------------------------------------------------------
# Tool adapters
# ---------------------------------------------------------------------------

def _native_dbcan(directory):
    """Native dbCAN outputs rebuilt from the raw rows kept in the SynComm evidence table."""
    from kolach.methods import dbcan

    rows = {method: [] for method in dbcan.SOURCES}
    with open(SYNCOMM_OUT / "kolach_evidence.tsv", newline="", encoding="utf-8") as handle:
        for row in csv.DictReader(handle, delimiter="\t"):
            if row["method"] == "dbcan":
                rows[row["dbcan_method"]].append(json.loads(row["dbcan_source_row"]))
    directory.mkdir(parents=True, exist_ok=True)
    methods_by_gene = {}
    for method, records in rows.items():
        source = dbcan.SOURCES[method]
        columns = list(dict.fromkeys(column for record in records for column in record))
        with open(directory / source.file, "w", newline="", encoding="utf-8") as handle:
            writer = csv.DictWriter(handle, columns, delimiter="\t", lineterminator="\n")
            writer.writeheader()
            writer.writerows(records)
        for record in records:
            methods_by_gene.setdefault(record[source.gene], set()).add(method)
    with open(directory / "overview.tsv", "w", newline="", encoding="utf-8") as handle:
        writer = csv.writer(handle, delimiter="\t", lineterminator="\n")
        writer.writerow(["Gene ID", "EC#", "dbCAN_hmm", "dbCAN_sub", "DIAMOND", "#ofTools", "Recommend Results"])
        for gene, methods in methods_by_gene.items():
            writer.writerow([gene, "-", "-", "-", "-", str(len(methods)), "GH13" if len(methods) > 1 else ""])
    return directory


@scenario
def methods_tables(out):
    from kolach import cli, integrate
    from kolach.methods import dbcan, deepkoala, graftm, kofam

    result = {"ko_list": digest(kofam.read_profiles(KEGG_DB / "kofam" / "ko_list")),
              "placements": digest(graftm.load_placements())}
    result["lineages"] = {package: sorted(graftm.package_lineages(KEGG_DB / "graftm" / f"{package}.gpkg"))
                          for package in graftm.PACKAGES}
    result["gate_genes"] = digest(graftm.gate_genes(SYNCOMM_OUT / "kolach_annotations.tsv"))
    inputs = shared_inputs(out)
    for name, text in {
        "profiles_bad_number": tsv(["knum", "threshold", "score_type", "definition"], ["K00001", "1_0", "full", "a"],
                                   ["K00002", "x", "full", "b"], ["K00003", "inf", "full", "c"]),
        "profiles_bad_type": tsv(["knum", "threshold", "score_type"], ["K00001", "-", "x"], ["K00002", "5", "both"]),
        "profiles_none": tsv(["knum", "threshold", "score_type"], ["K00001", "-", "full"]),
    }.items():
        result[name] = attempt(kofam.read_profiles, write(inputs / f"{name}.tsv", text))
    result["gate_missing"] = attempt(graftm.gate_genes, write(inputs / "gate.tsv", tsv(["gene_id", "accepted_ko"])))
    result["gate_empty"] = attempt(graftm.gate_genes, write(inputs / "gate_empty.tsv", ""))
    result["gate_edge"] = attempt(graftm.gate_genes, write(inputs / "gate_edge.tsv", tsv(
        ["gene_id", "accepted_ko", "alternative_kos"], ["a", "K10944", "K10945"], ["b", "-", "K10944;K11180"],
        ["c", "K10944,K10945", "K10944"], ["d", " K11181", "K11181 "])))

    # KOfam annotate: SynComm hits replayed through the real assignment and writer.
    hits = list(_kofam_hits())
    args = types.SimpleNamespace(database_dir=str(KEGG_DB), protein_fasta=str(SYNCOMM / "proteins.faa"), threads=1)
    with mock.patch.object(kofam, "check_dependencies"), mock.patch.object(kofam, "search_hits", return_value=hits):
        with open(out / "kofam_annotations.tsv", "w", encoding="utf-8") as handle:
            kofam.annotate(args, handle)

    # DeepKOALA annotate: the converted SynComm table, re-encoded as DeepKOALA's CSV.
    result["deepkoala"] = {}
    for label, csv_text in _deepkoala_csvs().items():
        result["deepkoala"][label] = attempt(_deepkoala_convert, deepkoala, csv_text, out / f"deepkoala_{label}.tsv",
                                             out / "deepkoala_db")

    # dbCAN: native outputs, summaries, evidence and their writers.
    native = _native_dbcan(out / "dbcan_native")
    genes = integrate.read_fasta_ids(SYNCOMM / "proteins.faa")
    # The SynComm run searched under Kolach's protective search IDs.
    id_map = {f"kolach_dbcan_{index:08d}": gene for index, gene in enumerate(genes)}
    summaries, evidence = dbcan.parse_outputs(native, genes, id_map)
    dbcan.write_table(out / "dbcan_overview.tsv", ["gene_id", *dbcan.SUMMARY_COLUMNS], summaries)
    dbcan.write_table(out / "dbcan_evidence.tsv", dbcan.EVIDENCE_COLUMNS, evidence)
    result["dbcan_summaries"] = digest(summaries)
    result["dbcan_evidence"] = digest(evidence)
    result["read_summary"] = digest(dbcan.read_summary(SYNCOMM_OUT / "dbcan_overview.tsv"))
    result["read_evidence"] = digest(dbcan.read_evidence(SYNCOMM_OUT / "kolach_evidence.tsv", genes))
    result["read_evidence_native"] = digest(dbcan.read_evidence(out / "dbcan_evidence.tsv", genes))
    summary_header = ["gene_id", *dbcan.SUMMARY_COLUMNS]
    for name, rows in {
        "summary_duplicate": [summary_header, ["a"] + ["-"] * 8 + ["0", "-"], ["a"] + ["-"] * 8 + ["0", "-"]],
        "summary_count": [summary_header, ["a"] + ["-"] * 7 + ["hmm"] + ["2", "-"]],
        "summary_number": [summary_header, ["a"] + ["-"] * 8 + ["1.5", "-"], ["b"] + ["-"] * 8 + ["x", "-"]],
        "summary_columns": [["gene_id", "dbcan_id"], ["a", "-"]],
        "summary_short": [summary_header, ["a", "-"]],
        "summary_empty_gene": [summary_header, [""] + ["-"] * 8 + ["0", "-"]],
    }.items():
        result[name] = attempt(dbcan.read_summary, write(inputs / f"{name}.tsv", tsv(*rows)))
    result["summary_empty_file"] = attempt(dbcan.read_summary, write(inputs / "summary_empty.tsv", ""))
    collide = write(inputs / "evidence_collide.tsv", tsv([*dbcan.EVIDENCE_COLUMNS, "dbcan_ec"],
                                                         ["a"] * (len(dbcan.EVIDENCE_COLUMNS) + 1)))
    result["evidence_alias_collision"] = attempt(dbcan.read_evidence, collide, ["a"])
    bad = write(inputs / "evidence_bad.tsv", tsv(dbcan.EVIDENCE_COLUMNS,
                                                 ["a", "hmm", "GH1", "2", "1", "1e-5", "0.5", "-", "-", "-", "{}"]))
    result["evidence_bad_end"] = attempt(dbcan.read_evidence, bad, ["a"])

    # The CLI's gene/genome map check.
    for name, text in {"map_ok": tsv(["gene_id", "genome"], ["a", "g"], ["b", "g"]),
                       "map_missing": tsv(["gene_id", "genome"], ["a", "g"]),
                       "map_duplicate": tsv(["gene_id", "genome"], ["a", "g"], ["a", "h"]),
                       "map_empty": tsv(["gene_id", "genome"], ["a", ""])}.items():
        result[name] = attempt(cli.check_gene_genome_map, write(inputs / f"{name}.tsv", text), ["a", "b"])
    return result


def _kofam_hits():
    with open(SYNCOMM_OUT / "kofam_annotations.tsv", newline="", encoding="utf-8") as handle:
        for row in csv.DictReader(handle, delimiter="\t"):
            yield {"gene_id": row["gene_id"], "ko": row["ko"], "e_value": float(row["e_value"]),
                   "bit_score": float(row["bit_score"]), "domain_e_value": float(row["domain_e_value"]),
                   "domain_bit_score": float(row["domain_bit_score"])}


def _deepkoala_csvs():
    with open(SYNCOMM_OUT / "deepkoala_annotations.tsv", newline="", encoding="utf-8") as handle:
        rows = list(csv.reader(handle, delimiter="\t"))
    def encode(records):
        buffer = io.StringIO()
        csv.writer(buffer, lineterminator="\n").writerows(records)
        return buffer.getvalue()
    return {"syncomm": encode(rows), "header_only": encode(rows[:1]), "empty": "",
            "quoted": encode([rows[0], ["g,1", "K00001", "0.5", "0.4", "*"], ['g"2', "K00002\nK00003", "", "", ""]]),
            "crlf": encode(rows[:50]).replace("\n", "\r\n")}


def _deepkoala_convert(deepkoala, csv_text, output, db_dir):
    (db_dir / "deepkoala" / "202608").mkdir(parents=True, exist_ok=True)

    def inference(input_path, output_path, **options):
        Path(output_path).write_text(csv_text, encoding="utf-8")

    infer = types.ModuleType("deepkoala.infer")
    infer.inference = inference
    args = types.SimpleNamespace(database_dir=str(db_dir), deepkoala_release="latest",
                                 protein_fasta=str(SYNCOMM / "proteins.faa"), threads=1)
    with mock.patch.dict(sys.modules, {"deepkoala.infer": infer}), \
            mock.patch.object(deepkoala, "setup_resources_link"):
        deepkoala.annotate(args, output)
    return output.read_text(encoding="utf-8")


def main():
    verify_source()
    name, out = sys.argv[1], Path(sys.argv[2])
    if out.exists():
        shutil.rmtree(out)
    out.mkdir(parents=True)
    returns = SCENARIOS[name](out)
    text = json.dumps(returns, indent=1, sort_keys=True)
    # Paths inside messages and metadata name this run's output directory.
    (out / "returns.json").write_text(text.replace(str(out), "<OUT>") + "\n")


if __name__ == "__main__":
    main()
