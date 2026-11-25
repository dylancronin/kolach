"""Integration cases, run once per implementation in a fresh process.

    PYTHONPATH=<src> python cases.py <case> <output directory>

Each case writes the gene table and evidence table (or error.json with the
exception's type and message) into the output directory. Inputs: the SynComm
run, the bundled examples, hand-written edge cases and the inputs of the
integration parity tests.
"""

import bz2
import gzip
import itertools
import json
import os
from pathlib import Path
import sys

import numpy

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
SYNCOMM = ROOT / "tests" / "annoguild_validation" / "syncomm"
OUT = SYNCOMM / "kolach_output"
EXAMPLES = ROOT / "examples"
KEGG_DB = Path("/fs/scratch/PDS0325/Cronin/kolach-db")
INPUTS = HERE / "work" / "inputs"


def tsv(*rows):
    return "".join("\t".join(row) + "\n" for row in rows)


EDGE = {
    "kofam.tsv": tsv(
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
        ["g7", "K00009", "NA", "full", "1e400", "1.5e-61", "8.1e-55", "None", "n/a", "NA"],
        ["g7", "K00010", "rescued", "full", "inf", "50", "1e-6", "", "", "rescued inf threshold"],
    ),
    "kofam_ints.tsv": tsv(["gene_id", "ko", "threshold", "bit_score", "score_type"],
                          ["g1", "K00001", "100", "150", "full"], ["g2", "K00002", "100", "50", "full"]),
    "deepkoala.tsv": tsv(
        ["#name", "predict_label", "probability", "threshold", "annotate"],
        ["g1", "K00001", "0.9", "0.5", ""], ["g1", "K00001", "0.95", "0.5", ""],
        ["g2", "K00002,K00003", "0.2", "0.5", "*"], ["g3", "K00004", "", "0.5", ""], ["g4", "-", "0.9", "0.5", ""],
        ["g5", "K00005|K00006", "0.5", "0.5", " * "], ["g6", "K00007/K00008", "0.1", "nan", ""],
        ["g7", "K00009", " 0.7 ", "0.5", "NA"]),
    "deepkoala_simple.tsv": tsv(["name", "predict_label"], ["g1", "K00001"], ["g2", "K00002 K00003"], ["g3", ""]),
    # Columns already named as the adapter's targets, or under both names.
    "deepkoala_targets.tsv": tsv(
        ["gene_id", "predict_label", "deepkoala_score", "deepkoala_threshold", "deepkoala_annotate"],
        ["g1", "K00001", "0.95", "0.5", "*"], ["g2", "K00002", "0.3", "0.5", ""], ["g3", "K00003", "0.7", "0.5", "-"]),
    "deepkoala_both.tsv": tsv(
        ["Name", "KO", "Probability", "deepkoala_threshold", "Annotate", "extra"],
        ["g1", "K00001", "0.95", "0.5", "", "x"], ["g2", "K00002", "0.3", "0.5", "*", "y"]),
    "eggnog_targets.tsv": tsv(["gene_id", "ko", "eggnog_bit_score", "eggnog_evalue"],
                              ["g1", "K00001", "200", "1e-30"], ["g2", "K00002,K00003", "61", "1.63e-165"]),
    "eggnog_upper.tsv": tsv(["#Query", "KEGG_ko", "Score", "EValue"], ["g1", "ko:K00001", "200", "1e-30"]),
    "eggnog.tsv": "## emapper\n# comment\n" + tsv(
        ["#query", "seed_ortholog", "evalue", "score", "KEGG_ko"],
        ["g1", "s", "1e-30", "200", "ko:K00001,ko:K00002"], ["g1", "s", "1e-40", "200", "ko:K00001"],
        ["g2", "s", "1e-3", "300", "ko:K00003"], ["g3", "s", "", "300", "ko:K00004"],
        ["g4", "s", "1e-30", "60", "-"], ["g5", "s", "0", "60.0", "ko:K00005,ko:K00005"],
        ["g6", "s", "1.63e-165", "99.9", "ko:K00006,ko:K00007"], ["g7", "s", "1e-05", "60", "ko:K00009"],
    ) + "## end\n# footer\n",
}
# The inputs of tests/test_integration_parity.py's metric/precedence test.
METRICS = {
    "kofam.tsv": "gene_id\tko\tassignment\tbit_score\te_value\tdomain_bit_score\tdomain_e_value\tthreshold\t"
                 "score_type\tdefinition\n"
                 "gene\tK00001\tbelow\t200\t0\t80\t0\t100\tfull\tweak\n"
                 "gene\tK00001\tthreshold\t100\t1e-5\t50\t1e-3\t100\tfull\tstrong\n"
                 "gene\tK00001\tthreshold\t100\t1e-5\t50\t1e-3\t100\tfull\ttied\n"
                 "gene\tK00002\t-\t300\t0\t-\t-\t100\tdomain\tmissing domain\n"
                 "gene\tK00003\trescued\t80\t1e-6\t40\t1e-2\t100\tfull\trescue\n"
                 "gene\tK00004\t-\tbad\tinf\t-\t-\t100\tfull\tunknown\n",
    "deepkoala.tsv": "name\tpredict_label\tprobability\tthreshold\tannotate\n"
                     "gene\tK00001\t0.4\t0.5\t*\ngene\tK00001\t0.9\t0.95\t-\ngene\tK00002\t0.5\t0.5\t-\n"
                     "gene\tK00003\tbad\t0.5\t-\n",
}
METRICS_EGGNOG = ("## metadata\n# comment\n#query\tkegg_ko\tscore\tevalue\tdescription\n"
                  "gene\tK00001,K00002\t60\t1e-5\tgeneric\ngene\tK00001\t90\t1e-3\tweak duplicate\n"
                  "gene\tK00002\t60\t0\tsingleton protection\ngene\tK00003\tbad\t0\tunknown\n# footer\n")
INVALID = [("kofam", "gene_id\n"), ("deepkoala", "wrong\tko\n"), ("eggnog", "#query\tscore\n"),
           ("kofam", "gene_id\tko\n \tK00001\n"), ("deepkoala", "name\tpredict_label\n \tK00001\n"),
           ("eggnog", "#query\tkegg_ko\n \tK00001\n"), ("eggnog", "## only comments\n# x\n"),
           ("kofam", "gene_id\tko\nNA\tK00001\n"), ("kofam", "gene_id\tko\n"), ("eggnog", "#query\tkegg_ko\n")]
# Irregular tables and values from the adversarial review: (case, tool argument, file text).
IRREGULAR = [
    ("large_int_eggnog", "eggnog_tsv", "#query\tscore\tevalue\tKEGG_ko\ng1\t9007199254740993\t0\tK00001\n"),
    ("signed_zero_kofam", "kofam_tsv", "gene_id\tko\tbit_score\tthreshold\tscore_type\ng1\tK00001\t-0.0\t-1\tfull\n"
                                       "g2\tK00001\t0.0\t-1\tfull\ng3\tK00002\t-0.0\t-1\tfull\ng3\tK00003\t0\t-1\tfull\n"),
    ("signed_zero_eggnog", "eggnog_tsv", "#query\tscore\tevalue\tKEGG_ko\ng1\t200\t0\tko:K00001\n"
                                         "g2\t200\t-0.0\tko:K00001\ng3\t200\t-0.0\tko:K00002,ko:K00003\n"),
    ("short_rows_kofam", "kofam_tsv", "gene_id\tko\tbit_score\tthreshold\ng1\tK00001\t200\t100\ng2\tK00002\n"),
    ("long_first_row_kofam", "kofam_tsv", "gene_id\tko\tbit_score\tthreshold\nx\tg1\tK00001\t200\t100\n"
                                          "y\tg2\tK00002\n"),
    ("long_later_row_kofam", "kofam_tsv", "gene_id\tko\tbit_score\tthreshold\ng1\tK00001\t200\t100\n"
                                          "g2\tK00002\t1\t2\t3\n"),
    ("duplicate_names_kofam", "kofam_tsv", "gene_id\tko\tko\tthreshold\ng1\tK00001\tK00002\t100\n"),
    ("duplicate_names_deepkoala", "deepkoala_tsv", "name\tpredict_label\tname\ng1\tK00001\tg9\n"),
    ("whitespace_line_kofam", "kofam_tsv", "gene_id\tko\tbit_score\tthreshold\ng1\tK00001\t200\t100\n   \n"
                                           "g2\tK00002\t50\t100\n"),
    ("unterminated_quote_kofam", "kofam_tsv", 'gene_id\tko\tdefinition\ng1\tK00001\t"open\ng2\tK00002\tx\n'),
    ("short_rows_eggnog", "eggnog_tsv", "#query\tscore\tevalue\tKEGG_ko\ng1\t200\t1e-30\tko:K00001\ng2\t200\n"),
    ("long_row_eggnog", "eggnog_tsv", "#query\tscore\tevalue\tKEGG_ko\ng1\t200\t1e-30\tko:K00001\tx\n"),
    ("duplicate_names_eggnog", "eggnog_tsv", "#query\tscore\tevalue\tKEGG_ko\tquery\ng1\t200\t1e-30\tK00001\tq\n"),
    ("unterminated_quote_eggnog", "eggnog_tsv", '#query\tscore\tevalue\tKEGG_ko\tdesc\n'
                                                'g1\t200\t1e-30\tK00001\t"Hyp\ng2\t200\t1e-30\tK00002\tx\n'),
    ("python_whitespace", "kofam_tsv", "gene_id\tko\tassignment\tbit_score\tthreshold\tscore_type\n"
                                       "g1\x1f\tK00002\x1c\trescued\x1d\t200\t100\tfull\x1e\n"
                                       "g2\tK00003\t-\t\xa0150\t100\tfull\n"),
    ("blank_python_gene", "kofam_tsv", "gene_id\tko\n\x1f\tK00001\n"),
]
# This fixture checks the precise consequences of an E-value at the cutoff.
# Each column must change from the reference value to the expected new value.
CUTOFF_TIE = {
    "kolach_annotations.tsv": {
        "accepted_ko": ("-", "K00001"),
        "consensus_level": ("unannotated", "single_tool"),
        "evidence": ("-", "eggnog"),
        "eggnog_ko": ("-", "K00001"),
        "eggnog_evalue": ("1.0000000000000001e-23", "1e-23"),
    },
    "kolach_evidence.tsv": {
        "original_status": ("below_threshold", "threshold_passing"),
        "cross_method_status": ("below_threshold_unrescued", "accepted"),
        "consensus_level": ("unannotated", "single_tool"),
        "e_value": ("1.0000000000000001e-23", "1e-23"),
    },
}
EXPECTED_ERRORS = {
    "bom_eggnog", "bom_eggnog_header", "long_later_row_kofam", "unterminated_quote_kofam",
    "duplicate_names_eggnog", "unterminated_quote_eggnog", "blank_python_gene",
    *(f"invalid_{i}_{tool}" for i, (tool, _) in enumerate(INVALID[:8])),
    *(f"error_{i}" for i in range(12)),
}
POLICIES = list(itertools.product(("none", "disambiguate"), ("multiple", "priority")))


def prepare() -> None:
    INPUTS.mkdir(parents=True, exist_ok=True)
    for name, text in {**EDGE, **{f"metrics_{key}": value for key, value in METRICS.items()}}.items():
        (INPUTS / name).write_text(text)
    with gzip.open(INPUTS / "metrics_eggnog.tsv.gz", "wt") as stream:
        stream.write(METRICS_EGGNOG)
    (INPUTS / "db" / "kofam").mkdir(parents=True, exist_ok=True)
    (INPUTS / "db" / "kofam" / "ko_list").write_text("K00001\tMaster definition\n")
    (INPUTS / "db" / "ko_list").write_text("K00001\tLower precedence\n")
    for index, (tool, text) in enumerate(INVALID):
        (INPUTS / f"invalid_{index}_{tool}.tsv").write_text(text)
    with gzip.open(INPUTS / "fasta.faa.gz", "wt") as stream:
        stream.write(">b description\nM\n>a\nM\n>g1\nM\n")
    # Byte-order marks: pandas dropped one from KOfam/DeepKOALA headers; eggNOG and FASTA readers kept it.
    for name in ("kofam.tsv", "deepkoala.tsv", "eggnog.tsv"):
        (INPUTS / f"bom_{name}").write_text("\ufeff" + EDGE[name], encoding="utf-8")
    (INPUTS / "bom_eggnog_header.tsv").write_text("\ufeff" + EDGE["eggnog_upper.tsv"], encoding="utf-8")
    (INPUTS / "bom.faa").write_text("\ufeff>g1\nM\n>g2\nM\n", encoding="utf-8")
    for name, _, text in IRREGULAR:
        (INPUTS / f"{name}.tsv").write_text(text, encoding="utf-8")
    with bz2.open(INPUTS / "kofam.tsv.bz2", "wt") as stream:
        stream.write(EDGE["kofam.tsv"])
    (INPUTS / "cutoff_tie_eggnog.tsv").write_text("#query\tscore\tevalue\tKEGG_ko\ng1\t200\t1e-23\tK00001\n")


def cases() -> dict:
    syncomm = dict(protein_fasta=SYNCOMM / "proteins.faa", kofam_tsv=OUT / "kofam_annotations.tsv",
                   deepkoala_tsv=OUT / "deepkoala_annotations.tsv", eggnog_tsv=OUT / "eggnog_annotations.tsv")
    found = {
        "syncomm": dict(**syncomm, database_dir=KEGG_DB),
        "syncomm_dbcan": dict(**syncomm, database_dir=KEGG_DB, dbcan_tsv=OUT / "dbcan_overview.tsv",
                              dbcan_evidence_tsv=OUT / "kolach_evidence.tsv"),
        "syncomm_dbcan_overview_only": dict(**syncomm, dbcan_tsv=OUT / "dbcan_overview.tsv"),
        "syncomm_priority_none": dict(**syncomm, conflict_strategy="priority", eggnog_filter_multi="none"),
        "syncomm_relaxed": dict(**syncomm, heuristic_bitscore_fraction=0.5, heuristic_e_value=1e-3,
                                eggnog_min_bitscore=100.0, eggnog_max_evalue=1e-10),
        "dbcan_only": dict(dbcan_tsv=OUT / "dbcan_overview.tsv", dbcan_evidence_tsv=OUT / "kolach_evidence.tsv"),
        "empty": {},
        "edge_all": dict(kofam_tsv=INPUTS / "kofam.tsv", deepkoala_tsv=INPUTS / "deepkoala.tsv",
                         eggnog_tsv=INPUTS / "eggnog.tsv"),
        "edge_ints": dict(kofam_tsv=INPUTS / "kofam_ints.tsv", deepkoala_tsv=INPUTS / "deepkoala_simple.tsv"),
        "edge_eggnog_only": dict(eggnog_tsv=INPUTS / "eggnog.tsv", eggnog_min_bitscore=100),
        "edge_fasta": dict(protein_fasta=INPUTS / "fasta.faa.gz", kofam_tsv=INPUTS / "kofam.tsv"),
        "deepkoala_targets": dict(deepkoala_tsv=INPUTS / "deepkoala_targets.tsv", kofam_tsv=INPUTS / "kofam.tsv"),
        "deepkoala_both": dict(deepkoala_tsv=INPUTS / "deepkoala_both.tsv"),
        "eggnog_targets": dict(eggnog_tsv=INPUTS / "eggnog_targets.tsv", deepkoala_tsv=INPUTS / "deepkoala_targets.tsv"),
        "eggnog_upper": dict(eggnog_tsv=INPUTS / "eggnog_upper.tsv"),
        "bom_kofam_deepkoala": dict(kofam_tsv=INPUTS / "bom_kofam.tsv", deepkoala_tsv=INPUTS / "bom_deepkoala.tsv"),
        "bom_eggnog": dict(eggnog_tsv=INPUTS / "bom_eggnog.tsv"),
        "bom_eggnog_header": dict(eggnog_tsv=INPUTS / "bom_eggnog_header.tsv"),
        "bom_fasta": dict(protein_fasta=INPUTS / "bom.faa", kofam_tsv=INPUTS / "kofam.tsv"),
    }
    tools = ("kofam", "deepkoala", "eggnog")
    for size in (1, 2, 3):
        for active in itertools.combinations(tools, size):
            for filtering, strategy in POLICIES:
                found[f"examples_{'_'.join(active)}_{filtering}_{strategy}"] = dict(
                    **{f"{tool}_tsv": EXAMPLES / f"{tool}_annotations.tsv" for tool in active},
                    eggnog_filter_multi=filtering, conflict_strategy=strategy)
                found[f"edge_{'_'.join(active)}_{filtering}_{strategy}"] = dict(
                    **{f"{tool}_tsv": INPUTS / f"{tool}.tsv" for tool in active},
                    eggnog_filter_multi=filtering, conflict_strategy=strategy)
    for name, argument, _ in IRREGULAR:
        found[name] = {argument: INPUTS / f"{name}.tsv"}
    found["bz2_kofam"] = dict(kofam_tsv=INPUTS / "kofam.tsv.bz2")
    found["float32_fraction"] = dict(kofam_tsv=INPUTS / "kofam.tsv", heuristic_bitscore_fraction=numpy.float32(0.5))
    found["evalue_cutoff_tie"] = dict(eggnog_tsv=INPUTS / "cutoff_tie_eggnog.tsv", eggnog_max_evalue=1e-23)
    for filtering, strategy in POLICIES:
        found[f"metrics_{filtering}_{strategy}"] = dict(
            kofam_tsv=INPUTS / "metrics_kofam.tsv", deepkoala_tsv=INPUTS / "metrics_deepkoala.tsv",
            eggnog_tsv=INPUTS / "metrics_eggnog.tsv.gz", database_dir=INPUTS / "db",
            eggnog_filter_multi=filtering, conflict_strategy=strategy,
            heuristic_bitscore_fraction=0.8, heuristic_e_value=1e-6)
    for index, (tool, _) in enumerate(INVALID):
        found[f"invalid_{index}_{tool}"] = {f"{tool}_tsv": INPUTS / f"invalid_{index}_{tool}.tsv"}
    for index, options in enumerate([
        {"conflict_strategy": "bad"}, {"eggnog_filter_multi": "bad"}, {"eggnog_min_bitscore": -1},
        {"eggnog_min_bitscore": float("inf")}, {"eggnog_max_evalue": -1}, {"heuristic_e_value": float("nan")},
        {"heuristic_bitscore_fraction": 1.1}, {"eggnog_min_bitscore": "bad"}, {"protein_fasta": "missing-fasta"},
        {"deepkoala_tsv": "missing-table"}, {"dbcan_evidence_tsv": OUT / "kolach_evidence.tsv"},
        {"protein_fasta": INPUTS / "fasta.faa.gz", "dbcan_tsv": OUT / "dbcan_overview.tsv"},
    ]):
        found[f"error_{index}"] = options
    return found


def integration_entrypoint():
    from kolach import integrate

    expected = Path(os.environ["PYTHONPATH"]) / "kolach" / "integrate.py"
    if Path(integrate.__file__).resolve() != expected.resolve():
        raise RuntimeError(f"Expected {expected}, imported {integrate.__file__}. See RESULTS.md for archive setup.")
    return integrate.integrate_annotations


def run(name: str, out: Path) -> None:
    integrate_annotations = integration_entrypoint()
    out.mkdir(parents=True, exist_ok=True)
    for filename in ("error.json", "kolach_annotations.tsv", "kolach_evidence.tsv"):
        (out / filename).unlink(missing_ok=True)
    try:
        integrate_annotations(output_tsv=out / "kolach_annotations.tsv", **cases()[name])
    except Exception as error:  # the type and message are compared
        (out / "error.json").write_text(json.dumps([type(error).__name__, str(error)]) + "\n")


if __name__ == "__main__":
    if sys.argv[1] == "--prepare":
        prepare()
    else:
        run(sys.argv[1], Path(sys.argv[2]))
