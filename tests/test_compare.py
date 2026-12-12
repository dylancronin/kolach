"""Tests for kolach.analysis.compare (functional enrichment across groups of genomes)."""
import contextlib
import csv
import hashlib
import io
import json
from pathlib import Path
import tempfile
import unittest
from unittest import mock

import numpy as np
from scipy.stats import chi2_contingency

from kolach import cli
from kolach.analysis.compare import (
    UNGROUPED, assign_groups, compare_groups, kegg_pathways, occurrence_rows, r_seq, rao_score_test,
    read_genome_features, read_groups, read_groups_from_metadata, smoothing_spline_df, storey_qvalues,
)

FIXTURE = Path(__file__).parent / "fixtures" / "compare_qvalue_reference.json"
HIERARCHY = {"name": "ko00001", "children": [
    {"name": "09100 Metabolism", "children": [
        {"name": "09101 Carbohydrate metabolism", "children": [
            {"name": "00010 Glycolysis / Gluconeogenesis [PATH:ko00010]", "children": [
                {"name": "K00844  HK, glk; hexokinase [EC:2.7.1.1]"},
                {"name": "K00001  adh; alcohol dehydrogenase [EC:1.1.1.1]"}]},
            {"name": "00020 Citrate cycle (TCA cycle) [PATH:ko00020]", "children": [
                {"name": "K00001  adh; alcohol dehydrogenase [EC:1.1.1.1]"}]}]}]},
    {"name": "09180 Brite Hierarchies", "children": [
        {"name": "09183 Protein families", "children": [
            {"name": "02000 Transporters [BR:ko02000]", "children": [
                {"name": "K05559  mnhA; antiporter subunit A"}]}]}]},
]}


def write_tsv(path, columns, rows):
    with open(path, "w", encoding="utf-8", newline="") as handle:
        writer = csv.writer(handle, delimiter="\t", lineterminator="\n")
        writer.writerow(columns)
        writer.writerows(rows)
    return path


def read_tsv(path):
    with open(path, encoding="utf-8", newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


class TestStatistics(unittest.TestCase):
    def test_rao_score_is_pearson_chi_square(self):
        for present, totals in [([3, 0], [3, 3]), ([5, 2, 9], [10, 8, 12]), ([1, 4], [6, 5]),
                                ([0, 1, 3, 3], [3, 3, 4, 3])]:
            table = np.array([present, np.subtract(totals, present)]).T
            statistic, pvalue, _, _ = chi2_contingency(table, correction=False)
            score, p = rao_score_test(present, totals)
            self.assertAlmostEqual(score, statistic, places=10)
            self.assertAlmostEqual(p, pvalue, places=12)

    def test_constant_presence_has_no_signal(self):
        self.assertEqual(rao_score_test([3, 4], [3, 4]), (0.0, 1.0))
        self.assertEqual(rao_score_test([0, 0, 0], [3, 4, 2]), (0.0, 1.0))
        self.assertEqual(rao_score_test([1, 2], [3, 6])[0], 0.0)

    def test_rao_rejects_bad_counts(self):
        for present, totals in [([4, 0], [3, 3]), ([1], [3]), ([1, 0], [3, 0])]:
            with self.assertRaises(ValueError):
                rao_score_test(present, totals)

    def test_r_seq_matches_r_including_final_clamp(self):
        lambdas = r_seq(0.05, 0.95, 0.05)
        self.assertEqual(len(lambdas), 19)
        self.assertEqual(lambdas[-1], 0.95)
        self.assertEqual(r_seq(0.05, 0.07, 0.05), [0.05])
        self.assertEqual(len(r_seq(0.05, 0.15, 0.05)), 3)

    def test_smoothing_spline_has_requested_degrees_of_freedom(self):
        x = np.linspace(0.05, 0.95, 19)
        line = 2 * x + 1
        np.testing.assert_allclose(smoothing_spline_df(x, line), line, atol=1e-9)
        y = np.sin(6 * x)
        fitted = smoothing_spline_df(x, y)
        self.assertLess(np.sum((fitted - y) ** 2), np.sum((np.polyval(np.polyfit(x, y, 1), x) - y) ** 2))

    def test_qvalues_match_r_reference(self):
        cases = json.loads(FIXTURE.read_text(encoding="utf-8"))["cases"]
        expected_methods = {"smoother": "smoother", "smoother_qlambda": "smoother", "smoother_short": "smoother",
                            "ties": "smoother", "single_lambda": "single_lambda",
                            "qlambda_above_max_p": "fallback_lambda_0.2",
                            "fallback_lambda_0.2": "fallback_lambda_0.2",
                            "unavailable": "unavailable", "unavailable_three_lambdas": "unavailable"}
        self.assertEqual(set(cases), set(expected_methods))
        for name, case in cases.items():
            with self.subTest(name):
                ours = storey_qvalues(case["p"], case["qlambda"])
                self.assertEqual(ours["method"], expected_methods[name])
                if case["pi0"] is None:
                    self.assertIsNone(ours["qvalues"])
                    continue
                self.assertAlmostEqual(ours["pi0"], case["pi0"], delta=1e-4)
                np.testing.assert_allclose(ours["qvalues"], case["q"], rtol=1e-4, atol=1e-12)

    def test_tied_pvalues_get_equal_qvalues(self):
        p = [0.01, 0.01, 0.5, 0.5, 0.9, 0.2, 0.2, 0.7]
        q = storey_qvalues(p)["qvalues"]
        self.assertEqual(q[0], q[1])
        self.assertEqual(q[2], q[3])
        self.assertEqual(q[5], q[6])

    def test_small_maximum_lambda_is_an_error(self):
        with self.assertRaisesRegex(ValueError, "--qlambda"):
            storey_qvalues([0.001, 0.02, 0.03])


class TestInputs(unittest.TestCase):
    def setUp(self):
        self.temp = tempfile.TemporaryDirectory()
        self.tmp = Path(self.temp.name)
        self.columns = ["gene_id", "genome", "accepted_ko", "definition", "dbcan_id"]
        self.rows = [
            ["g1", "A1", "K00844", "hexokinase", "GH13_9;CBM48"],
            ["g2", "A1", "K00001", "alcohol dehydrogenase", "-"],
            ["g3", "A2", "K00844", "-", "GH13_9"],
            ["g4", "B1", "-", "-", "-"],
            ["g5", "B2", "K00001", "alcohol dehydrogenase", "GT2"],
            ["g6", "C1", "K05559", "antiporter", "-"],
        ]
        self.table = write_tsv(self.tmp / "annotations.tsv", self.columns, self.rows)
        self.groups = write_tsv(self.tmp / "groups.tsv", ["item", "group"],
                                [["A1", "a"], ["A2", "a"], ["B1", "b"], ["B2", "b"]])
        (self.tmp / "ko00001.json").write_text(json.dumps(HIERARCHY), encoding="utf-8")

    def tearDown(self):
        self.temp.cleanup()

    def test_read_groups_accepts_anvio_and_genome_headers(self):
        self.assertEqual(read_groups(self.groups)["B2"], "b")
        other = write_tsv(self.tmp / "g2.tsv", ["genome_name", "notes", "group"], [["A1", "n", "x"]])
        self.assertEqual(read_groups(other), {"A1": "x"})  # first column, any header, as in anvi'o
        for columns, rows in [(["group", "item"], [["x", "A1"]]), (["item", "label"], [["A1", "x"]]),
                              (["item", "group"], [["A1", "x"], ["A1", "y"]]), (["item", "group"], [["A1", ""]])]:
            with self.assertRaises(ValueError):
                read_groups(write_tsv(self.tmp / "bad.tsv", columns, rows))

    def test_features_per_genome(self):
        features = read_genome_features(self.table, ("ko", "pathway", "cazy"), database_dir=self.tmp)
        self.assertEqual(features["ko"]["A1"], {"K00844": "hexokinase", "K00001": "alcohol dehydrogenase"})
        self.assertEqual(features["ko"]["A2"], {"K00844": "-"})
        self.assertEqual(features["ko"]["B1"], {})
        self.assertEqual(set(features["pathway"]["A1"]), {"ko00010", "ko00020"})
        self.assertEqual(features["pathway"]["A2"], {"ko00010": "Glycolysis / Gluconeogenesis"})
        self.assertEqual(features["pathway"]["C1"], {})  # BRITE groups are not pathways
        self.assertEqual(set(features["cazy"]["A1"]), {"GH13_9", "CBM48"})

    def test_kegg_pathways_keeps_only_pathway_maps(self):
        mapping = kegg_pathways(self.tmp / "ko00001.json")
        self.assertEqual(mapping["K00001"], {"ko00010": "Glycolysis / Gluconeogenesis",
                                             "ko00020": "Citrate cycle (TCA cycle)"})
        self.assertNotIn("K05559", mapping)

    def test_genome_column(self):
        # Genomes come from the annotation table's genome column: one FASTA per genome, no gene-genome map.
        table = write_tsv(self.tmp / "nogenome.tsv", ["gene_id", "accepted_ko"], [["g1", "K00844"], ["g2", "-"]])
        with self.assertRaisesRegex(ValueError, "no 'genome' column"):
            read_genome_features(table)
        column = write_tsv(self.tmp / "column.tsv", ["gene_id", "bin", "accepted_ko"], [["g1", "X", "K00844"]])
        self.assertEqual(read_genome_features(column, genome_column="bin")["ko"], {"X": {"K00844": "-"}})
        empty = write_tsv(self.tmp / "empty.tsv", ["gene_id", "genome", "accepted_ko"],
                          [["g1", "X", "K00844"], ["g2", "", "-"]])
        with self.assertRaisesRegex(ValueError, "Missing gene or genome"):
            read_genome_features(empty)

    def test_input_errors(self):
        with self.assertRaisesRegex(ValueError, "dbcan_id"):
            read_genome_features(write_tsv(self.tmp / "t.tsv", ["gene_id", "genome", "accepted_ko"],
                                           [["g1", "A", "K00001"]]), ("cazy",))
        with self.assertRaisesRegex(ValueError, "single KO"):
            read_genome_features(write_tsv(self.tmp / "t.tsv", ["gene_id", "genome", "accepted_ko"],
                                           [["g1", "A", "K00001,K00002"]]))
        with self.assertRaisesRegex(ValueError, "Duplicate"):
            read_genome_features(write_tsv(self.tmp / "t.tsv", ["gene_id", "genome", "accepted_ko"],
                                           [["g1", "A", "K00001"], ["g1", "A", "-"]]))
        with self.assertRaisesRegex(ValueError, "Unknown feature"):
            read_genome_features(self.table, ("unknown",))

    def test_specialisation_features(self):
        pathways = write_tsv(self.tmp / "pathways.tsv", ["genome", "pathway", "called"], [
            [genome, pathway, called] for genome in ("A1", "A2", "B1", "B2", "C1")
            for pathway, called in (("p1", "True" if genome.startswith("A") else "False"), ("p2", "True"))])
        features = read_genome_features(self.table, ("specialisation",), metabolic_pathways=pathways)
        self.assertEqual(set(features["specialisation"]["A1"]), {"p1", "p2"})
        self.assertEqual(set(features["specialisation"]["B1"]), {"p2"})
        partial = write_tsv(self.tmp / "partial.tsv", ["genome", "pathway", "called"], [["A1", "p1", "True"]])
        with self.assertRaisesRegex(ValueError, "no rows"):
            read_genome_features(self.table, ("specialisation",), metabolic_pathways=partial)

    def test_module_presence_requires_assessments_and_keeps_false_genomes(self):
        columns = ["genome", "module_id", "module_name", "called"]
        rows = [[genome, "M00001", "Glycolysis", "True" if genome.startswith("A") else "False"]
                for genome in ("A1", "A2", "B1", "B2", "C1")]
        modules = write_tsv(self.tmp / "modules.tsv", columns, rows + [["other", "M00002", "ignored", "invalid"]])
        features = read_genome_features(self.table, ("module", "ko"), modules_table=modules)
        self.assertEqual(features["module"], {
            "A1": {"M00001": "Glycolysis"}, "A2": {"M00001": "Glycolysis"}, "B1": {}, "B2": {}, "C1": {},
        })
        self.assertIn("K00844", features["ko"]["A1"])
        write_tsv(modules, columns, rows[:-1])
        with self.assertRaisesRegex(ValueError, "1 genome.*no rows.*C1"):
            read_genome_features(self.table, ("module",), modules_table=modules)
        for invalid in ("invalid", "", "None", "nan"):
            write_tsv(modules, columns, [*rows[:-1], ["C1", "M00001", "Glycolysis", invalid]])
            with self.subTest(invalid=invalid), self.assertRaisesRegex(ValueError, "Expected a Boolean"):
                read_genome_features(self.table, ("module",), modules_table=modules)
        write_tsv(modules, columns, [*rows, ["A1", "M00002", "Signature", "True"]])
        with self.assertRaisesRegex(ValueError, "A2.*no assessment.*M00002"):
            read_genome_features(self.table, ("module",), modules_table=modules)
        write_tsv(modules, columns, [*rows, ["A1", "M00001", "Glycolysis", "False"]])
        with self.assertRaisesRegex(ValueError, "Duplicate assessment.*A1.*M00001"):
            read_genome_features(self.table, ("module",), modules_table=modules)
        with self.assertRaisesRegex(ValueError, "needs a kolach_kegg_modules.tsv"):
            read_genome_features(self.table, ("module",))

    def test_cazy_substrate_features(self):
        columns = ["genome", "substrate", "dram2_rules", "called"]
        rows = [
            [genome, sub, rule, "True" if (sub == "CAZy-Cellulose" and genome.startswith("A")) or sub == "CAZy-Chitin" else "False"]
            for genome in ("A1", "A2", "B1", "B2", "C1")
            for sub, rule in (("CAZy-Cellulose", "Cellulose"), ("CAZy-Chitin", "Chitin"))
        ]
        table = write_tsv(self.tmp / "cazy_substrates.tsv", columns, rows + [["other", "CAZy-Pectin", "Pectin", "invalid"]])
        features = read_genome_features(self.table, ("cazy-substrate",), cazy_substrates_table=table)
        self.assertEqual(features["cazy-substrate"]["A1"], {"CAZy-Cellulose": "Cellulose", "CAZy-Chitin": "Chitin"})
        self.assertEqual(features["cazy-substrate"]["B1"], {"CAZy-Chitin": "Chitin"})
        # Minimal 3-column table (without dram2_rules) defaults description to "-".
        minimal = write_tsv(self.tmp / "cazy_minimal.tsv", ["genome", "substrate", "called"],
                            [[genome, "CAZy-Cellulose", "True" if genome == "A1" else "False"]
                             for genome in ("A1", "A2", "B1", "B2", "C1")])
        min_features = read_genome_features(self.table, ("cazy-substrate",), cazy_substrates_table=minimal)
        self.assertEqual(min_features["cazy-substrate"]["A1"], {"CAZy-Cellulose": "-"})
        self.assertEqual(min_features["cazy-substrate"]["B1"], {})
        # Missing genome or missing table fails cleanly.
        partial = write_tsv(self.tmp / "cazy_partial.tsv", ["genome", "substrate", "called"], [["A1", "CAZy-Cellulose", "True"]])
        with self.assertRaisesRegex(ValueError, "no rows"):
            read_genome_features(self.table, ("cazy-substrate",), cazy_substrates_table=partial)
        with self.assertRaisesRegex(ValueError, "needs a kolach_cazy_substrates.tsv"):
            read_genome_features(self.table, ("cazy-substrate",))

    def test_read_groups_from_metadata(self):
        meta = write_tsv(self.tmp / "meta.tsv", ["genome", "habitat", "completeness"], [
            ["A1", "soil", "99.1"],
            ["A2", "soil", "95.0"],
            ["B1", "marine", "92.3"],
            ["B2", "-", "88.0"],
            ["C1", "", "90.0"],
        ])
        self.assertEqual(read_groups_from_metadata(meta, "habitat"), {"A1": "soil", "A2": "soil", "B1": "marine"})
        with self.assertRaisesRegex(ValueError, "not found in metadata"):
            read_groups_from_metadata(meta, "nonexistent")
        with self.assertRaisesRegex(ValueError, "cannot be empty"):
            read_groups_from_metadata(meta, "   ")
        all_empty = write_tsv(self.tmp / "empty_col.tsv", ["genome", "habitat"], [["A1", ""], ["A2", "-"]])
        with self.assertRaisesRegex(ValueError, "No non-empty group values"):
            read_groups_from_metadata(all_empty, "habitat")

    def test_assign_groups(self):
        genomes = ["A1", "A2", "B1", "B2", "C1"]
        groups = read_groups(self.groups)
        assigned, ungrouped = assign_groups(genomes, groups)
        self.assertEqual(ungrouped, ["C1"])
        self.assertNotIn("C1", assigned)
        assigned, _ = assign_groups(genomes, groups, include_ungrouped=True)
        self.assertEqual(assigned["C1"], UNGROUPED)
        with self.assertRaisesRegex(ValueError, "not in the annotation table"):
            assign_groups(["A1", "B1"], groups)
        with self.assertRaisesRegex(ValueError, "two groups"):
            assign_groups(["A1", "A2"], {"A1": "a", "A2": "a"})
        self.assertEqual(assign_groups(["A1", "C1"], {"A1": "a"}, include_ungrouped=True)[0],
                         {"A1": "a", "C1": UNGROUPED})
        with self.assertRaisesRegex(ValueError, "reserved"):
            assign_groups(["A1", "B1", "C1"], {"A1": "a", "B1": UNGROUPED}, include_ungrouped=True)

    def test_occurrence_rows(self):
        features = read_genome_features(self.table)["ko"]
        assigned, _ = assign_groups(list(features), read_groups(self.groups))
        groups, rows = occurrence_rows(features, assigned)
        self.assertEqual(groups, ["a", "b"])
        by_feature = {row["feature"]: row for row in rows}
        # Only in the excluded genome: kept with zero counts, as anvi'o does.
        self.assertEqual((by_feature["K05559"]["p_a"], by_feature["K05559"]["p_b"]), (0.0, 0.0))
        self.assertEqual(by_feature["K05559"]["associated_groups"], "-")
        self.assertEqual(by_feature["K00844"]["p_a"], 1.0)
        self.assertEqual(by_feature["K00844"]["p_b"], 0.0)
        self.assertEqual(by_feature["K00844"]["N_b"], 2)
        self.assertEqual(by_feature["K00844"]["description"], "hexokinase")
        self.assertEqual(by_feature["K00844"]["associated_groups"], "a")
        self.assertEqual(by_feature["K00001"]["associated_groups"], "-")


class TestCompareCommand(unittest.TestCase):
    def setUp(self):
        self.temp = tempfile.TemporaryDirectory()
        self.tmp = Path(self.temp.name)
        rng = np.random.default_rng(0)
        rows, groups = [], []
        for index in range(20):
            genome, group = f"G{index}", "x" if index < 10 else "y"
            groups.append([genome, group])
            for feature in range(30):
                rate = 0.9 if (feature < 5 and group == "x") else 0.1 if feature < 5 else 0.5
                if rng.random() < rate:
                    rows.append([f"{genome}_{feature}", genome, f"K{feature + 1:05d}", f"def{feature}"])
        self.table = write_tsv(self.tmp / "annotations.tsv", ["gene_id", "genome", "accepted_ko", "definition"],
                               rows)
        self.groups = write_tsv(self.tmp / "groups.tsv", ["item", "group"], groups)

    def tearDown(self):
        self.temp.cleanup()

    def run_cli(self, *argv):
        with contextlib.redirect_stdout(io.StringIO()), contextlib.redirect_stderr(io.StringIO()) as err:
            try:
                cli.main(list(argv))
            except SystemExit as exit_:
                return exit_.code, err.getvalue()
        return 0, err.getvalue()

    def test_quiet_compare_suppresses_progress(self):
        with contextlib.redirect_stdout(io.StringIO()) as out, contextlib.redirect_stderr(io.StringIO()) as err:
            cli.main(["--quiet", "compare", "-a", str(self.table), "-g", str(self.groups),
                      "-o", str(self.tmp / "quiet")])
        self.assertEqual(out.getvalue(), "")
        self.assertNotIn("features tested", err.getvalue())
        self.assertNotIn("Please cite", err.getvalue())

    def test_end_to_end(self):
        code, _ = self.run_cli("compare", "--annotation-table", str(self.table), "--groups", str(self.groups),
                               "--output-dir", str(self.tmp / "out"))
        self.assertEqual(code, 0)
        rows = read_tsv(self.tmp / "out" / "kolach_compare_ko_enrichment.tsv")
        self.assertEqual(list(rows[0])[:6], ["feature", "description", "enrichment_score", "unadjusted_p_value",
                                             "adjusted_q_value", "associated_groups"])
        scores = [float(row["enrichment_score"]) for row in rows]
        self.assertEqual(scores, sorted(scores, reverse=True))
        top = {row["feature"] for row in rows[:5]}
        self.assertEqual(top, {f"K{i:05d}" for i in range(1, 6)})
        self.assertTrue(all(row["associated_groups"] == "x" for row in rows[:5]))
        occurrence = read_tsv(self.tmp / "out" / "kolach_compare_ko_occurrence.tsv")
        self.assertEqual(list(occurrence[0]), ["feature", "description", "associated_groups",
                                               "p_x", "N_x", "p_y", "N_y"])
        metadata = json.loads((self.tmp / "out" / "kolach_compare_metadata.json").read_text())
        self.assertEqual(metadata["groups"]["x"][0], "G0")
        self.assertEqual(metadata["features"]["ko"]["features"], len(rows))
        self.assertIn("sha256", metadata["inputs"]["annotations"])

    def test_module_comparison_end_to_end(self):
        columns = ["genome", "module_id", "module_name", "called"]
        rows = []
        for index in range(20):
            genome = f"G{index}"
            rows.extend([[genome, "M00001", "Glycolysis", index < 10],
                         [genome, "M00002", "Citrate cycle", 10 <= index < 15],
                         [genome, "M00003", "Gluconeogenesis", index % 5 == 0]])
        table = write_tsv(self.tmp / "modules.tsv", columns, rows)
        output = self.tmp / "out"
        code, err = self.run_cli("compare", "-a", str(self.table), "-g", str(self.groups),
                                 "-o", str(output), "-f", "module", "ko", "-M", str(table))
        self.assertEqual(code, 0, err)
        occurrence = {row["feature"]: row for row in read_tsv(output / "kolach_compare_module_occurrence.tsv")}
        row = occurrence["M00001"]
        self.assertEqual([row[key] for key in ("description", "associated_groups", "p_x", "N_x", "p_y", "N_y")],
                         ["Glycolysis", "x", "1.0", "10", "0.0", "10"])
        enrichment = read_tsv(output / "kolach_compare_module_enrichment.tsv")
        self.assertEqual(enrichment[0]["feature"], "M00001")
        self.assertAlmostEqual(float(enrichment[0]["enrichment_score"]), 20)
        self.assertLess(float(enrichment[0]["unadjusted_p_value"]), 0.001)
        self.assertTrue((output / "kolach_compare_ko_enrichment.tsv").is_file())
        metadata = json.loads((output / "kolach_compare_metadata.json").read_text())
        self.assertEqual(metadata["inputs"]["kegg_modules"],
                         {"path": str(table), "sha256": hashlib.sha256(table.read_bytes()).hexdigest()})
        self.assertEqual(metadata["features"]["module"]["features"], 3)

    def test_include_ungrouped_cli(self):
        groups = write_tsv(self.tmp / "partial_groups.tsv", ["item", "group"],
                           [[f"G{i}", "x"] for i in range(5)])
        code, _ = self.run_cli("compare", "--annotation-table", str(self.table), "--groups", str(groups),
                               "--output-dir", str(self.tmp / "out"), "--include-ungrouped")
        self.assertEqual(code, 0)
        metadata = json.loads((self.tmp / "out" / "kolach_compare_metadata.json").read_text())
        self.assertEqual(len(metadata["groups"][UNGROUPED]), 15)
        self.assertEqual(metadata["excluded_ungrouped_genomes"], [])
        code, err = self.run_cli("compare", "--annotation-table", str(self.table), "--groups", str(groups),
                                 "--output-dir", str(self.tmp / "out2"))
        self.assertEqual(code, 1)
        self.assertIn("two groups", err)

    def test_output_preserves_quoted_descriptions(self):
        descriptions = {
            "K00001": "enzyme\twith a tab",
            "K00002": "enzyme\nwith a newline",
            "K00003": 'enzyme "with quotes"',
            "K00004": "enzyme\r\nwith a Windows newline",
            "K00005": "enzyme\rwith a carriage return",
        }
        annotations = read_tsv(self.table)
        columns = list(annotations[0])
        for row in annotations:
            row["definition"] = descriptions.get(row["accepted_ko"], row["definition"])
        with self.table.open("w", encoding="utf-8", newline="") as handle:
            writer = csv.DictWriter(handle, columns, delimiter="\t")
            writer.writeheader()
            writer.writerows(annotations)
        paths = compare_groups(self.table, self.groups, self.tmp / "out", verbose=False)
        for table in ("ko_occurrence", "ko_enrichment"):
            with self.subTest(table=table):
                rows = read_tsv(paths[table])
                self.assertEqual(len(rows), 30)
                self.assertTrue(all(None not in row and None not in row.values() for row in rows))
                actual = {row["feature"]: row["description"] for row in rows}
                for ko, description in descriptions.items():
                    self.assertEqual(actual[ko], description)

    def test_cli_requirements(self):
        base = ["compare", "--annotation-table", str(self.table), "--groups", str(self.groups),
                "--output-dir", str(self.tmp / "out")]
        code, err = self.run_cli(*base, "--features", "pathway")
        self.assertEqual(code, 2)
        self.assertIn("--database-dir", err)
        code, err = self.run_cli(*base, "--features", "specialisation")
        self.assertIn("--metabolic-pathways-table", err)
        code, err = self.run_cli(*base, "--features", "module")
        self.assertEqual(code, 2)
        self.assertIn("--modules-table", err)
        code, err = self.run_cli(*base, "--qlambda", "0.01")
        self.assertEqual(code, 2)
        code, err = self.run_cli(*base, "--features", "cazy")
        self.assertEqual(code, 1)
        self.assertIn("dbcan_id", err)

    def test_pathway_feature_uses_cached_hierarchy(self):
        (self.tmp / "ko00001.json").write_text(json.dumps(HIERARCHY), encoding="utf-8")
        with mock.patch("kolach.kegg.pathways.download_kegg_hierarchy") as download:
            paths = compare_groups(self.table, self.groups, self.tmp / "out", features=("pathway",),
                                   database_dir=self.tmp, qlambda=0.5, verbose=False)
            download.assert_not_called()
        rows = read_tsv(paths["pathway_enrichment"])
        self.assertEqual({row["feature"] for row in rows}, {"ko00010", "ko00020"})

    def test_single_feature_is_rejected(self):
        table = write_tsv(self.tmp / "one.tsv", ["gene_id", "genome", "accepted_ko"],
                          [["a", "G0", "K00001"], ["b", "G10", "-"]])
        groups = write_tsv(self.tmp / "g.tsv", ["item", "group"], [["G0", "x"], ["G10", "y"]])
        with self.assertRaisesRegex(ValueError, "at least two features"):
            compare_groups(table, groups, self.tmp / "out", verbose=False)

    def test_compare_annotation_dir_autodiscovery_and_override(self):
        run_dir = self.tmp / "run"
        (run_dir / "annotations").mkdir(parents=True)
        (run_dir / "metabolism").mkdir(parents=True)
        (run_dir / "annotations" / "kolach_annotations.tsv").write_text(
            self.table.read_text(encoding="utf-8"), encoding="utf-8"
        )
        all_genomes = [f"G{i}" for i in range(20)]
        write_tsv(
            run_dir / "metabolism" / "kolach_metabolic_pathways.tsv",
            ["genome", "pathway", "called"],
            [[g, p, "True" if (p == "p1" and int(g[1:]) < 10) or p == "p2" else "False"]
             for g in all_genomes for p in ("p1", "p2")],
        )
        write_tsv(
            run_dir / "metabolism" / "kolach_kegg_modules.tsv",
            ["genome", "module_id", "module_name", "called"],
            [[g, m, f"mod {m}", "True" if (m == "M00001" and int(g[1:]) < 10) or m == "M00002" else "False"]
             for g in all_genomes for m in ("M00001", "M00002")],
        )

        # CLI requires either --annotation-table or --annotation-dir.
        code, err = self.run_cli("compare", "-g", str(self.groups), "-o", str(self.tmp / "out_missing"))
        self.assertEqual(code, 2)
        self.assertIn("--annotation-dir", err)

        # Auto-discover annotations, metabolic pathways, and KEGG modules from --annotation-dir.
        out = self.tmp / "out_dir"
        code, err = self.run_cli(
            "compare", "-d", str(run_dir), "-g", str(self.groups), "-o", str(out),
            "-f", "ko", "specialisation", "module",
        )
        self.assertEqual(code, 0, err)
        self.assertTrue((out / "kolach_compare_ko_enrichment.tsv").is_file())
        self.assertTrue((out / "kolach_compare_specialisation_enrichment.tsv").is_file())
        self.assertTrue((out / "kolach_compare_module_enrichment.tsv").is_file())

        # Explicit override table wins over --annotation-dir auto-discovery.
        override_pathways = write_tsv(
            self.tmp / "override_pathways.tsv",
            ["genome", "pathway", "called"],
            [[g, p, "True" if (p == "custom_p1" and int(g[1:]) < 10) or p == "custom_p2" else "False"]
             for g in all_genomes for p in ("custom_p1", "custom_p2")],
        )
        out_override = self.tmp / "out_override"
        code, err = self.run_cli(
            "compare", "-d", str(run_dir), "-m", str(override_pathways), "-g", str(self.groups),
            "-o", str(out_override), "-f", "specialisation",
        )
        self.assertEqual(code, 0, err)
        rows = read_tsv(out_override / "kolach_compare_specialisation_enrichment.tsv")
        self.assertEqual({row["feature"] for row in rows}, {"custom_p1", "custom_p2"})

        # Missing annotations in --annotation-dir fails cleanly.
        empty_run = self.tmp / "empty_run"
        empty_run.mkdir()
        code, err = self.run_cli("compare", "-d", str(empty_run), "-g", str(self.groups), "-o", str(self.tmp / "out_e"))
        self.assertEqual(code, 1)
        self.assertIn("kolach_annotations.tsv", err)

        # Nonexistent --annotation-dir fails even when --annotation-table is also passed.
        code, err = self.run_cli(
            "compare", "-d", str(self.tmp / "nonexistent_dir"), "-a", str(self.table),
            "-g", str(self.groups), "-o", str(self.tmp / "out_bad_dir"),
        )
        self.assertEqual(code, 1)
        self.assertIn("--annotation-dir not found", err)

    def test_cazy_substrate_comparison_end_to_end(self):
        run_dir = self.tmp / "cazy_run"
        (run_dir / "annotations").mkdir(parents=True)
        (run_dir / "metabolism").mkdir(parents=True)
        (run_dir / "annotations" / "kolach_annotations.tsv").write_text(
            self.table.read_text(encoding="utf-8"), encoding="utf-8"
        )
        all_genomes = [f"G{i}" for i in range(20)]
        columns = ["genome", "substrate", "dram2_rules", "counts_toward_guild", "called"]
        rows = []
        for index, genome in enumerate(all_genomes):
            rows.extend([
                [genome, "CAZy-Cellulose", "Cellulose", "True", str(index < 10)],
                [genome, "CAZy-Pectin", "Pectin", "True", str(10 <= index < 15)],
                [genome, "CAZy-Chitin", "Chitin", "True", str(index % 5 == 0)],
            ])
        substrates = write_tsv(run_dir / "metabolism" / "kolach_cazy_substrates.tsv", columns, rows)

        # Auto-discovery from --annotation-dir.
        out = self.tmp / "out_cazy_sub"
        code, err = self.run_cli(
            "compare", "-d", str(run_dir), "-g", str(self.groups), "-o", str(out),
            "-f", "cazy-substrate",
        )
        self.assertEqual(code, 0, err)
        occ = {row["feature"]: row for row in read_tsv(out / "kolach_compare_cazy-substrate_occurrence.tsv")}
        self.assertEqual(occ["CAZy-Cellulose"]["description"], "Cellulose")
        self.assertEqual(occ["CAZy-Cellulose"]["associated_groups"], "x")
        self.assertEqual((occ["CAZy-Cellulose"]["p_x"], occ["CAZy-Cellulose"]["p_y"]), ("1.0", "0.0"))
        enr = read_tsv(out / "kolach_compare_cazy-substrate_enrichment.tsv")
        self.assertEqual(enr[0]["feature"], "CAZy-Cellulose")
        self.assertAlmostEqual(float(enr[0]["enrichment_score"]), 20.0)
        metadata = json.loads((out / "kolach_compare_metadata.json").read_text())
        self.assertEqual(
            metadata["inputs"]["cazy_substrates"],
            {"path": str(substrates), "sha256": hashlib.sha256(substrates.read_bytes()).hexdigest()},
        )

        # Explicit override via -C/--cazy-substrates-table.
        override = write_tsv(
            self.tmp / "override_cazy.tsv",
            ["genome", "substrate", "called"],
            [[g, sub, "True" if (sub == "CAZy-Alginate" and int(g[1:]) < 10) or sub == "CAZy-Ulvan" else "False"]
             for g in all_genomes for sub in ("CAZy-Alginate", "CAZy-Ulvan")],
        )
        out_override = self.tmp / "out_cazy_override"
        code, err = self.run_cli(
            "compare", "-d", str(run_dir), "-C", str(override), "-g", str(self.groups),
            "-o", str(out_override), "-f", "cazy-substrate",
        )
        self.assertEqual(code, 0, err)
        rows = read_tsv(out_override / "kolach_compare_cazy-substrate_enrichment.tsv")
        self.assertEqual({row["feature"] for row in rows}, {"CAZy-Alginate", "CAZy-Ulvan"})

        # Missing table fails cleanly.
        code, err = self.run_cli(
            "compare", "-a", str(self.table), "-g", str(self.groups),
            "-o", str(self.tmp / "out_cazy_missing"), "-f", "cazy-substrate",
        )
        self.assertEqual(code, 2)
        self.assertIn("--cazy-substrates-table", err)

    def test_compare_metadata_and_group_column_end_to_end(self):
        meta = write_tsv(
            self.tmp / "metadata.tsv",
            ["genome", "habitat", "completeness"],
            [[f"G{i}", "x" if i < 10 else "y", f"{90 + i % 10}"] for i in range(20)],
        )
        out_groups = self.tmp / "out_via_groups"
        out_meta = self.tmp / "out_via_meta"
        code1, err1 = self.run_cli("compare", "-a", str(self.table), "-g", str(self.groups), "-o", str(out_groups))
        self.assertEqual(code1, 0, err1)
        code2, err2 = self.run_cli(
            "compare", "-a", str(self.table), "-z", str(meta), "-l", "habitat", "-o", str(out_meta)
        )
        self.assertEqual(code2, 0, err2)
        # Exact parity with --groups for both occurrence and enrichment tables.
        self.assertEqual(
            (out_groups / "kolach_compare_ko_occurrence.tsv").read_bytes(),
            (out_meta / "kolach_compare_ko_occurrence.tsv").read_bytes(),
        )
        self.assertEqual(
            (out_groups / "kolach_compare_ko_enrichment.tsv").read_bytes(),
            (out_meta / "kolach_compare_ko_enrichment.tsv").read_bytes(),
        )
        md = json.loads((out_meta / "kolach_compare_metadata.json").read_text())
        self.assertEqual(md["group_column"], "habitat")
        self.assertIn("metadata", md["inputs"])
        self.assertNotIn("groups", md["inputs"])

        # CLI validation: must give either --groups OR both --metadata and --group-column, not both.
        for bad in (
            ["compare", "-a", str(self.table), "-o", str(self.tmp / "bad1")],
            ["compare", "-a", str(self.table), "-z", str(meta), "-o", str(self.tmp / "bad2")],
            ["compare", "-a", str(self.table), "-l", "habitat", "-o", str(self.tmp / "bad3")],
            ["compare", "-a", str(self.table), "-g", str(self.groups), "-z", str(meta), "-l", "habitat",
             "-o", str(self.tmp / "bad4")],
            ["compare", "-a", str(self.table), "-g", str(self.groups), "-z", str(meta),
             "-o", str(self.tmp / "bad5")],
        ):
            with self.subTest(bad=bad):
                code, err = self.run_cli(*bad)
                self.assertEqual(code, 2, err)
                self.assertIn("--groups", err)


if __name__ == "__main__":
    unittest.main()
