"""Compare the refactor with upstream db5a5ce.

Two intentional differences are allowed: rescued KOfam alternatives are
preserved, and E-values are parsed with correct rounding (the reference's
pandas parser misread 1.5e-61 as 1.4999999999999999e-61). Numeric
columns that previously contained only integers may use float text.
"""
import csv
import gzip
import inspect
import itertools
import math
from pathlib import Path
import tempfile
import unittest
from unittest.mock import patch

import numpy as np

from kolach.analysis import integrate as current
from tests.reference import integrate_db5a5ce as previous

TOOLS = ("kofam", "deepkoala", "eggnog")
KOS = ("K00001", "K00002", "K00003")
STATUSES = ("threshold_passing", "below_threshold", "unknown")


def subsets(values):
    return [
        set(value for value, enabled in zip(values, mask) if enabled)
        for mask in itertools.product((False, True), repeat=len(values))
    ]


def records_for(tool, statuses, kos=KOS):
    records = []
    for ko, status in zip(kos, statuses):
        if status is None:
            continue
        records.append(previous.make_evidence_record(
            "gene", ko, tool, status, bit_score=100.0, e_value=0.0,
            domain_bit_score=80.0, domain_e_value=1e-10,
            score_type="full", threshold=60.0, assignment="threshold",
            deepkoala_probability=0.9, deepkoala_threshold=0.5,
            eggnog_sources=[{"group": ko, "is_multi": False, "status": status}],
        ))
    return records


# Keep the frozen implementation unchanged. Apply only the new policy to its
# adjudication result, so all summary metrics and audit fields remain checked.
_original_adjudicate = previous.adjudicate_gene


def preserved_previous_decision(*args, **kwargs):
    bound = inspect.signature(_original_adjudicate).bind(*args, **kwargs)
    accepted, alternatives, level, evidence = _original_adjudicate(*args, **kwargs)
    alternatives = set(alternatives)
    if "kofam" in bound.arguments["active_tools"]:
        alternatives.update(bound.arguments["rescued_kos"].get("kofam", set()))
    alternatives.discard(accepted)
    return accepted, alternatives, level, evidence


def previous_decision(gene, filtering, strategy):
    # Build the oracle's indexes independently. Reusing the refactor's indexes
    # here would hide a categorization error in both expected and actual results.
    tool_records = {tool: [] for tool in gene.active_tools}
    for record in gene.records:
        if record["method"] in tool_records:
            tool_records[record["method"]].append(record)
    confident, candidates, rescued = {}, {}, {}
    for tool, records in tool_records.items():
        for status, target in [
            ("threshold_passing", confident), ("below_threshold", candidates),
            ("heuristic_rescued", rescued),
        ]:
            kos = {record["ko"] for record in records if record["original_status"] == status}
            if kos:
                target[tool] = kos
    retained, dropped, narrowed, unresolved = previous.disambiguate_eggnog(
        set(confident.get("eggnog", set())), tool_records, gene.active_tools,
        confident, candidates, rescued, filtering,
    )
    if retained:
        confident["eggnog"] = retained
    decision = preserved_previous_decision(
        gene.active_tools, confident, candidates, rescued, dropped, strategy,
    )
    accepted, alternatives, level, evidence = decision
    audit = previous.annotate_evidence_records(
        gene.gene_id, gene.records, tool_records, gene.active_tools,
        {accepted} if accepted != "-" else set(), alternatives, accepted, level,
        dropped, narrowed, unresolved,
    )
    return decision, (retained, dropped, narrowed, unresolved), audit


def assert_gene_parity(gene, filtering, strategy, case):
    expected, groups, expected_audit = previous_decision(gene, filtering, strategy)
    current._disambiguate_gene(gene, filtering)
    current._resolve_gene(gene, strategy)
    actual = gene.accepted_ko, gene.alternatives, gene.consensus_level, gene.evidence
    actual_groups = gene.eggnog_retained, gene.eggnog_dropped, gene.narrowed_groups, gene.unresolved_groups
    # The decision fields of each audit row; metrics come from the hits table (PipelineParity).
    actual_audit = [(current.cross_method_status(gene, record),
                     ",".join(sorted(current.supporting_methods(gene, record))) or "-", gene.consensus_level)
                    for record in gene.records]
    expected_audit = [(row["cross_method_status"], row["supporting_methods"], row["consensus_level"])
                      for row in expected_audit]
    if actual != expected or actual_groups != groups or actual_audit != expected_audit:
        raise AssertionError(
            f"case={case!r}, filtering={filtering}, strategy={strategy}\n"
            f"decision: {actual!r} != {expected!r}\n"
            f"groups: {actual_groups!r} != {groups!r}\n"
            f"audit: {actual_audit!r} != {expected_audit!r}"
        )


def build_gene(records, active=TOOLS):
    gene = current.GeneAnnotation("gene", records, list(active))
    current._categorize_gene(gene)
    return gene


class ExhaustiveCategories(unittest.TestCase):
    def test_every_three_ko_category_assignment(self):
        profiles = []
        for tool in TOOLS:
            statuses = (None,) + STATUSES
            if tool == "kofam":
                statuses += ("heuristic_rescued",)
            # None means inactive; an all-absent tuple means active with no calls.
            choices = [(None, [])]
            for combination in itertools.product(statuses, repeat=len(KOS)):
                choices.append((combination, records_for(tool, combination)))
            profiles.append(choices)
        count = 0
        for configuration in itertools.product(*profiles):
            active = [tool for tool, (statuses, _) in zip(TOOLS, configuration) if statuses is not None]
            if not active:
                continue
            records = []
            for _, tool_records in configuration:
                records.extend(tool_records)
            case = tuple(statuses for statuses, _ in configuration)
            for filtering, strategy in itertools.product(("none", "disambiguate"), ("multiple", "priority")):
                assert_gene_parity(build_gene(records, active), filtering, strategy, case)
                count += 1
        self.assertEqual(count, 2_129_396)

    def test_every_two_row_eggnog_source_configuration(self):
        choices = [(set(), None)]
        for kos in subsets(KOS)[1:]:
            for status in STATUSES:
                choices.append((kos, status))
        count = 0
        for first, second in itertools.product(choices, repeat=2):
            sources = {}
            for index, (kos, status) in enumerate((first, second)):
                for ko in kos:
                    sources.setdefault(ko, []).append({
                        "group": index, "is_multi": len(kos) > 1, "status": status,
                    })
            eggnog = []
            rank = {"threshold_passing": 2, "below_threshold": 1, "unknown": 0}
            for ko, ko_sources in sources.items():
                status = max((source["status"] for source in ko_sources), key=rank.get)
                record = records_for("eggnog", [status], [ko])[0]
                record["eggnog_sources"] = ko_sources
                record["eggnog_shared_seed_hit"] = any(source["is_multi"] for source in ko_sources)
                eggnog.append(record)
            for trusted, candidates in itertools.product(subsets(KOS), repeat=2):
                records = eggnog + records_for(
                    "kofam", ["threshold_passing"] * len(trusted), sorted(trusted),
                ) + records_for(
                    "deepkoala", ["below_threshold"] * len(candidates), sorted(candidates),
                )
                for filtering, strategy in itertools.product(("none", "disambiguate"), ("multiple", "priority")):
                    case = first, second, trusted, candidates
                    assert_gene_parity(build_gene(records), filtering, strategy, case)
                    count += 1
        self.assertEqual(count, 123_904)

    def test_larger_and_repeated_groups(self):
        kos = tuple(f"K{index:05}" for index in range(1, 7))
        records = records_for("eggnog", ["threshold_passing"] * len(kos), kos)
        for record in records:
            record["eggnog_sources"] = [
                {"group": group, "is_multi": True, "status": "threshold_passing"}
                for group in range(4)
            ]
        records.extend(records_for("kofam", ["heuristic_rescued"], kos[:1]))
        records.extend(records_for("deepkoala", ["threshold_passing"] * 2, kos[1:3]))
        for filtering, strategy in itertools.product(("none", "disambiguate"), ("multiple", "priority")):
            assert_gene_parity(build_gene(records), filtering, strategy, "six KOs, four repeated groups")


def adjudicate(active_tools, confident, candidates, rescued, dropped):
    """The consensus rules alone, for already categorised KO sets."""
    gene = current.GeneAnnotation("", [], list(active_tools))
    gene.confident, gene.candidates, gene.rescued, gene.eggnog_dropped = confident, candidates, rescued, dropped
    current._resolve_gene(gene)
    return gene.accepted_ko, gene.alternatives, gene.consensus_level, gene.evidence


class RescuedKofamPreservation(unittest.TestCase):
    def test_rescue_survives_each_consensus_path(self):
        cases = [
            ({"eggnog": {"K00002"}}, {}, {"K00001"}, "K00002"),
            ({"eggnog": {"K00002", "K00003"}}, {}, {"K00001"}, "-"),
            ({"eggnog": {"K00002"}, "deepkoala": {"K00002"}}, {}, {"K00001"}, "K00002"),
            ({"eggnog": {"K00002"}, "deepkoala": {"K00003"}}, {}, {"K00001"}, "-"),
            ({}, {"deepkoala": {"K00002"}}, {"K00001", "K00002"}, "K00002"),
            ({"eggnog": {"K00001"}}, {}, {"K00001"}, "K00001"),
        ]
        for confident, candidates, rescued, expected in cases:
            with self.subTest(confident=confident, rescued=rescued):
                accepted, alternatives, _, _ = adjudicate(
                    list(TOOLS), confident, candidates, {"kofam": rescued}, set(),
                )
                self.assertEqual(accepted, expected)
                self.assertEqual(alternatives & rescued, rescued - {accepted})
                self.assertNotIn(accepted, alternatives)

    def test_inactive_kofam_is_not_preserved(self):
        result = adjudicate(
            ["eggnog"], {"eggnog": {"K00002"}}, {},
            {"kofam": {"K00001"}}, set(),
        )
        self.assertEqual(result[1], set())


def read_rows(path):
    with open(path, newline="", encoding="utf-8") as handle:
        return list(csv.reader(handle, delimiter="\t"))


EVALUE_COLUMNS = {"kofam_evalue", "eggnog_evalue", "e_value", "domain_e_value"}
NUMERIC_COLUMNS = EVALUE_COLUMNS | {
    "kofam_bit_score", "kofam_threshold", "eggnog_bit_score", "deepkoala_score",
    "bit_score", "domain_bit_score", "bit_score_threshold", "e_value_threshold",
    "deepkoala_probability", "deepkoala_threshold",
}


def same_metric(column: str, old: str, new: str) -> bool:
    """Compare TSV text, allowing numeric formatting only in the affected columns."""
    if old == new:
        return True
    if column not in NUMERIC_COLUMNS:
        return False
    if ":" in old:
        pairs = [(a.partition(":"), b.partition(":")) for a, b in zip(old.split(","), new.split(","))]
        return old.count(",") == new.count(",") and all(
            a[:2] == b[:2] and same_metric(column, a[2], b[2]) for a, b in pairs)
    try:
        a, b = float(old), float(new)
    except ValueError:
        return False
    if old.lstrip("+-").isdigit() and new == old + ".0":
        return True
    return (column in EVALUE_COLUMNS and new == repr(b) and math.isfinite(a) and math.isfinite(b)
            and math.copysign(1, a) == math.copysign(1, b) and abs(a - b) <= max(math.ulp(a), math.ulp(b)))


class PipelineParity(unittest.TestCase):
    def assert_same_table(self, new_path, old_path, returned, extra_columns=()):
        old, new = read_rows(old_path), read_rows(new_path)
        self.assertEqual(new[0], old[0] + list(extra_columns))
        self.assertEqual(len(new), len(old))
        width = len(old[0])
        for old_row, new_row in zip(old[1:], new[1:]):
            for column, old_cell, new_cell in zip(old[0], old_row, new_row[:width], strict=True):
                self.assertTrue(same_metric(column, old_cell, new_cell), (column, old_cell, new_cell))
        # The returned table is the written text.
        self.assertEqual([returned.columns, *map(list, returned.rows())], new)

    def compare(self, **kwargs):
        with tempfile.TemporaryDirectory() as directory:
            directory = Path(directory)
            old_path, new_path = directory / "old/summary.tsv", directory / "new/summary.tsv"
            with patch.object(previous, "adjudicate_gene", preserved_previous_decision):
                previous.integrate_annotations(**kwargs, output_tsv=old_path)
            actual = current.integrate_annotations(**kwargs, output_tsv=new_path)
            self.assert_same_table(new_path, old_path, actual.summary, extra_columns=current.EGGNOG_EXTRA_COLUMNS)
            self.assert_same_table(new_path.parent / "kolach_evidence.tsv", old_path.parent / "kolach_evidence.tsv",
                                   actual.evidence)
        return actual

    def test_all_example_tool_and_policy_combinations(self):
        examples = Path(__file__).resolve().parents[1] / "examples"
        for active in subsets(TOOLS)[1:]:
            for filtering, strategy in itertools.product(("none", "disambiguate"), ("multiple", "priority")):
                with self.subTest(active=active, filtering=filtering, strategy=strategy):
                    kwargs = {tool + "_tsv": examples / (tool + "_annotations.tsv") for tool in active}
                    self.compare(**kwargs, eggnog_filter_multi=filtering, conflict_strategy=strategy)

    # Per-record helpers of the reference, replaced by the hits tables and the per-gene steps.
    REMOVED = {"adjudicate_gene", "annotate_evidence_records", "build_gene_summary_row", "disambiguate_eggnog",
               "export_tables", "extract_deepkoala_records", "extract_eggnog_records", "extract_kofam_records",
               "format_metric_value", "make_evidence_record", "read_eggnog_tsv", "select_kofam_scores"}

    def test_public_signatures(self):
        public = {name for name, _ in inspect.getmembers(previous, inspect.isfunction) if not name.startswith("_")}
        self.assertEqual({name for name in public if not hasattr(current, name)}, self.REMOVED)
        for name in sorted(public - self.REMOVED):
            parameters = list(inspect.signature(getattr(current, name)).parameters.values())
            if name == "integrate_annotations":
                # Optional supplementary tables leave every original parameter intact.
                self.assertEqual([p.name for p in parameters[-2:]], ["dbcan_tsv", "dbcan_evidence_tsv"])
                for parameter in parameters[-2:]:
                    self.assertIsNone(parameter.default)
                    self.assertEqual(parameter.kind, inspect.Parameter.POSITIONAL_OR_KEYWORD)
                parameters = parameters[:-2]
            expected = inspect.signature(getattr(previous, name)).parameters.values()
            self.assertEqual([(p.name, p.kind, p.default) for p in parameters],
                             [(p.name, p.kind, p.default) for p in expected], name)

    def test_empty_and_fasta_ordering(self):
        self.compare()
        with tempfile.TemporaryDirectory() as directory:
            directory = Path(directory)
            fasta = directory / "genes.faa.gz"
            with gzip.open(fasta, "wt") as stream:
                stream.write(">b description\nM\n>a\nM\n")
            kofam = directory / "kofam.tsv"
            for content in ("", "gene_id\tko\n"):
                kofam.write_text(content)
                self.compare(protein_fasta=fasta, kofam_tsv=kofam)
            kofam.write_text("gene_id\tko\tassignment\nextra\tK00001\tthreshold\n")
            self.compare(protein_fasta=fasta, kofam_tsv=kofam)

    def test_duplicate_fasta_ids_are_rejected(self):
        # The reference emitted one summary row per duplicate header, each carrying
        # the same evidence; duplicate IDs are now rejected as ambiguous input.
        with tempfile.TemporaryDirectory() as directory:
            directory = Path(directory)
            fasta = directory / "genes.faa"
            fasta.write_text(">b description\nM\n>a\nM\n>b duplicate\nM\n")
            kofam = directory / "kofam.tsv"
            kofam.write_text("gene_id\tko\tassignment\nb\tK00001\tthreshold\n")
            with self.assertRaisesRegex(ValueError, "duplicate gene ID"):
                current.integrate_annotations(protein_fasta=fasta, kofam_tsv=kofam)

    def test_metric_boundaries_duplicates_and_definition_precedence(self):
        with tempfile.TemporaryDirectory() as directory:
            directory = Path(directory)
            kofam = directory / "kofam.tsv"
            kofam.write_text(
                "gene_id\tko\tassignment\tbit_score\te_value\tdomain_bit_score\tdomain_e_value\tthreshold\tscore_type\tdefinition\n"
                "gene\tK00001\tbelow\t200\t0\t80\t0\t100\tfull\tweak\n"
                "gene\tK00001\tthreshold\t100\t1e-5\t50\t1e-3\t100\tfull\tstrong\n"
                "gene\tK00001\tthreshold\t100\t1e-5\t50\t1e-3\t100\tfull\ttied\n"
                "gene\tK00002\t-\t300\t0\t-\t-\t100\tdomain\tmissing domain\n"
                "gene\tK00003\trescued\t80\t1e-6\t40\t1e-2\t100\tfull\trescue\n"
                "gene\tK00004\t-\tbad\tinf\t-\t-\t100\tfull\tunknown\n"
            )
            deepkoala = directory / "deepkoala.tsv"
            deepkoala.write_text(
                "name\tpredict_label\tprobability\tthreshold\tannotate\n"
                "gene\tK00001\t0.4\t0.5\t*\n"
                "gene\tK00001\t0.9\t0.95\t-\n"
                "gene\tK00002\t0.5\t0.5\t-\n"
                "gene\tK00003\tbad\t0.5\t-\n"
            )
            eggnog = directory / "eggnog.tsv.gz"
            with gzip.open(eggnog, "wt") as stream:
                stream.write(
                    "## metadata\n# comment\n#query\tkegg_ko\tscore\tevalue\tdescription\n"
                    "gene\tK00001,K00002\t60\t1e-5\tgeneric\n"
                    "gene\tK00001\t90\t1e-3\tweak duplicate\n"
                    "gene\tK00002\t60\t0\tsingleton protection\n"
                    "gene\tK00003\tbad\t0\tunknown\n# footer\n"
                )
            (directory / "kofam").mkdir()
            (directory / "kofam/ko_list").write_text("K00001\tMaster definition\n")
            (directory / "ko_list").write_text("K00001\tLower precedence\n")
            for filtering, strategy in itertools.product(("none", "disambiguate"), ("multiple", "priority")):
                result = self.compare(
                    kofam_tsv=kofam, deepkoala_tsv=deepkoala, eggnog_tsv=eggnog,
                    database_dir=directory, eggnog_filter_multi=filtering,
                    conflict_strategy=strategy, heuristic_bitscore_fraction=0.8,
                    heuristic_e_value=1e-6,
                )
                self.assertIn("Master definition", result.summary.row(0, named=True)["definition"])

    def test_validation_parity(self):
        cases = [
            {"conflict_strategy": "bad"}, {"eggnog_filter_multi": "bad"},
            {"eggnog_min_bitscore": -1}, {"eggnog_min_bitscore": np.inf},
            {"eggnog_max_evalue": -1}, {"heuristic_e_value": np.nan},
            {"heuristic_bitscore_fraction": 1.1}, {"eggnog_min_bitscore": "bad"},
            {"protein_fasta": "missing-fasta"}, {"deepkoala_tsv": "missing-table"},
        ]
        with tempfile.TemporaryDirectory() as directory:
            path = Path(directory) / "invalid.tsv"
            for tool, content in [
                ("kofam", "gene_id\n"), ("deepkoala", "wrong\tko\n"),
                ("eggnog", "#query\tscore\n"),
                ("kofam", "gene_id\tko\n \tK00001\n"),
                ("deepkoala", "name\tpredict_label\n \tK00001\n"),
                ("eggnog", "#query\tkegg_ko\n \tK00001\n"),
            ]:
                path.write_text(content)
                self.assert_same_error({tool + "_tsv": path})
        for kwargs in cases:
            self.assert_same_error(kwargs)

    def assert_same_error(self, kwargs):
        with self.assertRaises(Exception) as old:
            previous.integrate_annotations(**kwargs)
        with self.assertRaises(type(old.exception)) as new:
            current.integrate_annotations(**kwargs)
        self.assertEqual(str(new.exception), str(old.exception))


if __name__ == "__main__":
    unittest.main()
