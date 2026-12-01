"""Input/output contracts of kolach.utils.tables and the table readers built on it.

Expected values are written out by hand from the historical csv-module
behaviour (csv.DictReader / csv.writer), not produced by the code under test.
"""
import io
import json
import math
from pathlib import Path
import tempfile
import unittest

import polars as pl

from kolach.analysis import compare
from kolach.utils import tables
from kolach.metabolism import cazy, specialise
from kolach.metabolism.evaluate import read_tsv
from kolach.methods import dbcan


class TableTestCase(unittest.TestCase):
    def setUp(self):
        self.tmp = tempfile.TemporaryDirectory()
        self.dir = Path(self.tmp.name)

    def tearDown(self):
        self.tmp.cleanup()

    def write(self, name, text, encoding="utf-8"):
        path = self.dir / name
        with open(path, "w", encoding=encoding, newline="") as handle:
            handle.write(text)
        return path


class ReaderContract(TableTestCase):
    def rows(self, text, **options):
        frame = tables.read_table(self.write("t.tsv", text), **options)
        return list(frame.columns), [list(row) for row in frame.rows()]

    def test_values_stay_literal_text(self):
        columns, rows = self.rows("gene_id\tflag\tvalue\tscore\n001\tFalse\tNA\t1e5\nNone\tTrue\t\t-0\n")
        self.assertEqual(columns, ["gene_id", "flag", "value", "score"])
        self.assertEqual(rows, [["001", "False", "NA", "1e5"], ["None", "True", "", "-0"]])

    def test_bom_is_removed_from_the_first_column_name(self):
        self.assertEqual(self.rows("﻿gene_id\tvalue\n001\tx\n"), (["gene_id", "value"], [["001", "x"]]))

    def test_quoted_delimiters_newlines_and_quotes(self):
        text = 'gene_id\tvalue\n001\t"a\tb"\n002\t"c\nd"\n003\t"e""f"\n004\tg"h\n'
        self.assertEqual(self.rows(text)[1], [["001", "a\tb"], ["002", "c\nd"], ["003", 'e"f'], ["004", 'g"h']])

    def test_blank_lines_are_not_records(self):
        self.assertEqual(self.rows("gene_id\tvalue\n\n001\ta\n\n\n002\tb\n\n")[1], [["001", "a"], ["002", "b"]])

    def test_line_endings(self):
        for text in ("gene_id\tvalue\r\n001\ta\r\n", "gene_id\tvalue\r001\ta\r", "gene_id\tvalue\n001\ta"):
            self.assertEqual(self.rows(text), (["gene_id", "value"], [["001", "a"]]))

    def test_header_only_and_empty_header_names(self):
        self.assertEqual(self.rows("gene_id\tvalue\n"), (["gene_id", "value"], []))
        # Names come from the csv module's header, never from polars.
        self.assertEqual(self.rows("a\t\tb\n1\t2\t3\n"), (["a", "", "b"], [["1", "2", "3"]]))

    def test_whitespace_line_in_one_column_table_is_a_record(self):
        # csv keeps it as a value.
        self.assertEqual(self.rows("gene_id\n   \n001\n")[1], [["   "], ["001"]])

    def test_unterminated_quote_reads_like_the_csv_module(self):
        self.assertEqual(self.rows('gene_id\tvalue\n001\t"a\tb\n')[1], [["001", "a\tb\n"]])

    def test_bare_carriage_returns_and_nul_bytes_read_like_the_csv_module(self):
        # polars would not split at a bare CR / would end the field at NUL.
        self.assertEqual(self.rows("a\tb\r\r\tx\r")[1], [["", "x"]])
        self.assertEqual(self.rows("a\tb\n1\t2\n\r\tx\n")[1], [["1", "2"], ["", "x"]])
        self.assertEqual(self.rows("gene_id\tgenome\ng1\x00\tG1\n")[1], [["g1\x00", "G1"]])

    def test_structural_errors(self):
        cases = {
            "": "Missing or duplicate column names",
            "\n\ngene_id\tvalue\n001\ta\n": "Missing or duplicate column names",  # a blank first line
            "gene_id\tgene_id\n1\t2\n": "Missing or duplicate column names",
            "gene_id\tvalue\n001\n": "wrong number of TSV fields",
            "gene_id\tvalue\n001\ta\textra\n": "wrong number of TSV fields",
            "gene_id\tvalue\n   \n": "wrong number of TSV fields",
        }
        for text, message in cases.items():
            with self.subTest(text=text), self.assertRaisesRegex(ValueError, message):
                tables.read_table(self.write("bad.tsv", text))

    def test_projection_still_checks_every_record(self):
        path = self.write("t.tsv", "a\tb\tc\n1\t2\t3\n4\t5\n")
        with self.assertRaisesRegex(ValueError, "wrong number"):
            tables.read_table(path, columns=["a"])
        path = self.write("t.tsv", "a\tb\tc\n1\t2\t3\n")
        frame = tables.read_table(path, columns=["c", "a"])
        self.assertEqual(list(frame.columns), ["c", "a"])
        self.assertEqual(frame.rows(), [("3", "1")])
        self.assertEqual(frame.dtypes, [pl.String, pl.String])
        with self.assertRaisesRegex(ValueError, "Missing required column"):
            tables.read_table(path, required=["d"])

    def test_fast_path_and_csv_records_agree(self):
        text = "gene_id\tvalue\tnote\r\n001\t\tNA\r\n 002 \tx y\t#\r\n"
        path = self.write("t.tsv", text)
        shape = tables.scan_table(path)
        fast = tables.parse_table(path, shape, columns=["note", "gene_id"])
        slow = tables._parse_with_csv(path, [2, 0], ["note", "gene_id"], "\t", "utf-8-sig")
        self.assertFalse(tables._csv_records_needed(path))
        self.assertEqual((fast.columns, fast.rows()), (slow.columns, slow.rows()))
        self.assertEqual(fast.rows(), [("NA", "001"), ("#", " 002 ")])

    def test_quotes_blank_lines_nul_and_bare_cr_take_the_csv_path(self):
        for text in ('a\tb\n"x"\t1\n', 'a\tb\nx\t"1"\n', '"a"\tb\nx\t1\n', '\ufeff"a"\tb\nx\t1\n',
                     "a\tb\nx\t1\n\n", "a\tb\nx\x00\t1\n", "a\tb\rx\t1\r", "a\tb\r\nx\t1\r"):
            with self.subTest(text=text):
                path = self.write("t.tsv", text)
                shape = tables.scan_table(path)
                self.assertTrue(shape.blank_lines or tables._csv_records_needed(path))

    def test_quotes_inside_fields_stay_on_the_polars_path(self):
        # As in the real ko_list: `streptomycin 3"-kinase`. The csv module reads these quotes literally.
        path = self.write("t.tsv", 'knum\tdefinition\r\nK10673\tstreptomycin 3"-kinase\r\nK03042\tsubunit A"\r\n')
        self.assertFalse(tables._csv_records_needed(path))
        self.assertEqual(tables.read_table(path).rows(),
                         [("K10673", 'streptomycin 3"-kinase'), ("K03042", 'subunit A"')])
        self.assertTrue(tables._csv_records_needed(self.write("c.csv", 'a,b\nx,"y"\n'), ","))
        self.assertFalse(tables._csv_records_needed(self.write("c.csv", 'a,b\nx,y"\n'), ","))

    def test_quote_and_carriage_return_at_a_chunk_boundary(self):
        prefix = "a\tb\n" + "x" * ((1 << 20) - 5)
        for tail, needed in (('\t"y"\n', True), ("\ty\r\n", False), ("\ty\rz\t1\n", True)):
            with self.subTest(tail=tail):
                self.assertEqual(tables._csv_records_needed(self.write("t.tsv", prefix + tail)), needed)

    def test_header_only_files_never_reach_polars(self):
        # polars strips a BOM that the csv module keeps with encoding='utf-8', then finds no data.
        for text in ("\ufeff", "\ufeff\n", "a\tb\r\n"):
            with self.subTest(text=text):
                path = self.write("t.tsv", text)
                frame = tables.parse_table(path, tables.scan_table(path, encoding="utf-8"))
                self.assertEqual((frame.height, frame.dtypes), (0, [pl.String] * frame.width))

    def test_a_column_selected_twice_is_an_error(self):
        path = self.write("t.tsv", "a\tb\n1\t2\n")
        with self.assertRaisesRegex(ValueError, "more than once"):
            tables.parse_table(path, tables.scan_table(path), columns=["a", "a"])

    def test_read_tsv_keeps_its_return_shape(self):
        path = self.write("t.tsv", "gene_id\tvalue\n001\tNA\n")
        self.assertEqual(read_tsv(path), (["gene_id", "value"], [{"gene_id": "001", "value": "NA"}]))
        self.assertEqual(read_tsv(self.write("h.tsv", "gene_id\n")), (["gene_id"], []))


class WriterContract(TableTestCase):
    def text(self, frame, **options):
        buffer = io.StringIO()
        tables.write_table(frame, buffer, **options)
        return buffer.getvalue()

    def test_float_text_matches_python_str(self):
        values = [0.1, 1e-05, 1e16, 123456789012345.6, -0.0, 1.7976931348623157e308, 2.5, math.inf]
        frame = pl.DataFrame({"x": values + [None]})
        expected = "x\n" + "".join(f"{value}\n" for value in values) + "-\n"
        self.assertEqual(self.text(frame, na_rep="-", float_format=str), expected)
        self.assertEqual(self.text(frame, na_rep="-"), expected)
        # NaN is a value, not a missing one: written as the formatter writes it.
        self.assertEqual(self.text(pl.DataFrame({"x": [math.nan]}), na_rep="-"), "x\nnan\n")

    def test_floats_are_formatted_by_python_like_the_original_writers(self):
        # Each value goes through the given Python formatter, as the original
        # csv.writer code did, so subnormals follow the process's floating-point
        # mode exactly as before (pyhmmer enables flush-to-zero). Integration's
        # export keeps pandas and Series.astype(str); see test_integrate.
        values = [5e-324, 2.2e-308, 1e-310, 0.1]
        expected = "x\n" + "".join(f"{value}\n" for value in values)
        self.assertEqual(self.text(pl.DataFrame({"x": values}), float_format=str), expected)
        self.assertEqual(self.text(pl.DataFrame({"x": values})), "x\n" + "".join(f"{value!r}\n" for value in values))

    def test_quoting_booleans_order_and_line_endings(self):
        frame = pl.DataFrame({"b": ["tab\there", 'quote"d', "new\nline", ""], "a": [True, False, True, False]})
        self.assertEqual(self.text(frame, columns=["a", "b"], lineterminator="\r\n"),
                         'a\tb\r\nTrue\t"tab\there"\r\nFalse\t"quote""d"\r\nTrue\t"new\nline"\r\nFalse\t\r\n')

    def test_single_empty_field_is_quoted_like_csv(self):
        self.assertEqual(self.text(pl.DataFrame({"a": ["", "x"]})), 'a\n""\nx\n')

    def test_integers_and_column_selection(self):
        frame = pl.DataFrame({"n": [1, None], "s": ["x", None]})
        self.assertEqual(self.text(frame, columns=["s", "n"], na_rep="NA"), "s\tn\nx\t1\nNA\tNA\n")

    def test_records_keep_each_python_type(self):
        rows = [{"n": 1, "x": 0.5, "flag": True, "text": None}, {"n": 2.0, "x": 3, "flag": "", "text": "t"}]
        path = self.dir / "r.tsv"
        tables.write_records(rows, path, ["n", "x", "flag", "text", "missing"])
        self.assertEqual(path.read_text(), "n\tx\tflag\ttext\tmissing\n1\t0.5\tTrue\t\t\n2.0\t3\t\tt\t\n")
        tables.write_records([], path, ["a", "b"])
        self.assertEqual(path.read_text(), "a\tb\n")
        tables.write_records([{"a": math.nan}], path, ["a"])
        self.assertEqual(path.read_text(), "a\nnan\n")
        with self.assertRaises(ValueError):  # as csv.DictWriter: unknown keys are errors
            tables.write_records([{"a": 1, "b": 2}], path, ["a"])


class Helpers(unittest.TestCase):
    def test_first_problem_follows_row_then_check_order(self):
        first = pl.Series([False, True, True])
        second = pl.Series([True, False, False])
        with self.assertRaisesRegex(ValueError, "second at 0"):
            tables.raise_first_problem([(first, lambda row: f"first at {row}"), (second, lambda row: f"second at {row}")])
        with self.assertRaisesRegex(ValueError, "first at 1"):
            tables.raise_first_problem([(first, lambda row: f"first at {row}"), (second & False, lambda row: "")])
        tables.raise_first_problem([(first & False, lambda row: "never")])

    def test_unique_values_parses_each_value_once(self):
        calls = []

        def parse(value):
            calls.append(value)
            if value == "bad":
                raise ValueError("bad value")
            return value.upper()

        parsed = tables.unique_values(pl.Series(["a", "b", "a", "bad", "b"]), parse)
        self.assertEqual(calls, ["a", "b", "bad"])
        self.assertEqual(parsed["a"], "A")
        self.assertIsInstance(parsed["bad"], ValueError)

    def test_null_mask_entries_are_not_failures(self):
        tables.raise_first_problem([(pl.Series([None, False], dtype=pl.Boolean), lambda row: "never")])

    def test_repeated_rows_marks_later_occurrences_only(self):
        genomes, genes = pl.Series(["g", "g", "h", "g", None, None]), pl.Series(["a", "b", "a", "a", "x", "x"])
        self.assertEqual(tables.repeated_rows(genomes, genes).to_list(), [False, False, False, True, False, True])

    def test_strip_uses_python_whitespace(self):
        # Rust's whitespace set (polars' strip_chars) excludes the information separators \x1c-\x1f.
        values = pl.Series([" a ", "\x1cb\x1f", "\u3000c", None])
        self.assertEqual(tables.strip(values).to_list(), ["a", "b", "c", None])

    def test_lookup_maps_python_values_and_nulls_the_rest(self):
        values = pl.Series(["a", "b", "a"])
        self.assertEqual(tables.lookup(values, {"a": 1}, dtype=pl.Int64).to_list(), [1, None, 1])
        self.assertEqual(tables.lookup(values, {}, dtype=pl.Int64).to_list(), [None, None, None])
        self.assertEqual(tables.lookup(values, {"a": ["x", "y"], "b": []}, dtype=pl.List(pl.String)).to_list(),
                         [["x", "y"], [], ["x", "y"]])


class ConsumerRegressions(TableTestCase):
    """Edge cases of the migrated readers, with expectations from the original loops."""

    def test_compare_first_usable_description_and_presence(self):
        annotations = self.write("a.tsv", "gene_id\tgenome\taccepted_ko\tdefinition\n"
                                          "1\tNA\tK00001\t-\n2\tNA\tK00001\t\n3\tNA\tK00001\tfirst\n"
                                          "4\tNA\tK00001\tsecond\n5\tNone\t-\t\n6\tNone\t K00002 \t\n")
        features = compare.read_genome_features(annotations)
        self.assertEqual(features, {"ko": {"NA": {"K00001": "first"}, "None": {"K00002": "-"}}})
        self.assertEqual(list(features["ko"]), ["NA", "None"])

    def test_compare_dictionaries_keep_their_historical_order(self):
        hierarchy = {"name": "ko00001", "children": [{"name": "A", "children": [{"name": "B", "children": [
            {"name": "00020 Second [PATH:ko00020]", "children": [{"name": "K00002  b"}]},
            {"name": "00010 First [PATH:ko00010]", "children": [{"name": "K00001  a"}, {"name": "K00002  b"}]},
        ]}]}]}
        (self.dir / "ko00001.json").write_text(json.dumps(hierarchy))
        annotations = self.write("a.tsv", "gene_id\tgenome\taccepted_ko\n1\tg\tK00001\n2\tg\tK00002\n")
        features = compare.read_genome_features(annotations, features=("pathway",), database_dir=self.dir)
        self.assertEqual(list(features["pathway"]["g"]), ["ko00010", "ko00020"])
        _, rows = compare.occurrence_rows({"g": {"K1": "-"}, "h": {}}, {"g": "A", "h": "B"})
        self.assertEqual(list(rows[0]), ["feature", "description", "associated_groups", "_present", "_sizes",
                                         "p_A", "N_A", "p_B", "N_B"])

    def test_compare_reports_the_first_failing_row(self):
        # Row 1 has a malformed dbCAN field, row 2 a malformed KO: the row-by-row loop met row 1 first.
        annotations = self.write("a.tsv", "gene_id\tgenome\taccepted_ko\tdbcan_id\n"
                                          "a\tg1\tK00001\tGH1;;GH2\nb\tg2\tK0001\t-\n")
        with self.assertRaisesRegex(ValueError, "Malformed dbcan_id for a: 'GH1;;GH2'"):
            compare.read_genome_features(annotations, features=("ko", "cazy"))
        annotations = self.write("b.tsv", "gene_id\tgenome\taccepted_ko\n"
                                          "a\tg1\tK00001\na\tg1\tK00002\n\tg2\tK00001\n")
        with self.assertRaisesRegex(ValueError, "Duplicate annotation for g1/a"):
            compare.read_genome_features(annotations)

    def test_compare_group_sizes_count_genomes_not_rows(self):
        annotations = self.write("a.tsv", "gene_id\tgenome\taccepted_ko\n"
                                          "1\tg1\tK00001\n2\tg1\tK00001\n3\tg2\t-\n4\tg3\tK00002\n")
        features = compare.read_genome_features(annotations)
        assigned = {"g1": "A", "g2": "A", "g3": "B"}
        _, rows = compare.occurrence_rows(features["ko"], assigned)
        self.assertEqual([(row["feature"], row["_present"], row["_sizes"]) for row in rows],
                         [("K00001", {"A": 1, "B": 0}, {"A": 2, "B": 1}),
                          ("K00002", {"A": 0, "B": 1}, {"A": 2, "B": 1})])
        self.assertEqual(rows[0]["p_A"], 0.5)

    def test_specialise_annotations_keep_map_genome_order(self):
        annotations = self.write("a.tsv", "gene_id\taccepted_ko\n001\tK00001\n002\t-\n")
        gene_map = self.write("m.tsv", "gene_id\tgenome\n002\tB\n001\tA\n009\tC\n")
        genomes = specialise.read_annotations(annotations, gene_genome_map=gene_map)
        self.assertEqual(genomes, {"B": {"002": set()}, "A": {"001": {"K00001"}}, "C": {}})
        self.assertEqual(list(genomes), ["B", "A", "C"])

    def test_product_with_an_empty_column_name(self):
        product = self.write("p.tsv", "genome\t\tX\nG1\ttrue\t0\nG2\t\tTrue\n")
        names, products = specialise.read_product(product)
        self.assertEqual(names, ["", "X"])
        self.assertEqual(list(products["G1"]), ["", "X"])

    def test_missing_columns_raise_key_error_as_before(self):
        from kolach.methods import kofam

        with self.assertRaisesRegex(KeyError, "threshold"):
            kofam.read_profiles(self.write("ko_list", "knum\tscore_type\nK00001\tfull\n"))
        with self.assertRaisesRegex(KeyError, "gene_id"):
            specialise.marker_summary(self.write("m.tsv", "status\tgenome\nrefined\tG\n"), {"G": {"g1": set()}})
        with self.assertRaisesRegex(KeyError, "gene_id"):
            cazy.read_gene_pairs(self.write("a.tsv", "dbcan_family_ec\n-\n"), {"g": "G"})

    def test_compare_descriptions_only_for_accepted_kos(self):
        annotations = self.write("a.tsv", "gene_id\tdefinition\talternative_kos\taccepted_ko\n"
                                          "g1\tG1\tK00001\tK00002\ng2\tG2\tK00001\t-\n")
        features = compare.read_genome_features(annotations, genome_column="definition", ko_column="alternative_kos")
        self.assertEqual(features, {"ko": {"G1": {"K00001": "-"}, "G2": {"K00001": "-"}}})

    def test_product_without_pathway_columns(self):
        product = self.write("p.tsv", "genome\nNA\nNone\n")
        names, products = specialise.read_product(product)
        self.assertEqual((names, products), ([], {"NA": {}, "None": {}}))
        self.assertIsNot(products["NA"], products["None"])

    def test_cazy_gene_pairs(self):
        annotations = self.write("a.tsv", "gene_id\tdbcan_family_ec\n1\tgh5;3.2.1.4|GH13;EC:3.2.1.1\n2\t-\n")
        pairs = cazy.read_gene_pairs(annotations, {"1": "g", "2": "g"}, ["empty"])
        self.assertEqual(pairs, {"g": {"1": {"GH5;EC:3.2.1.4", "GH13;EC:3.2.1.1"}, "2": set()}, "empty": {}})

    def test_dbcan_alias_collision_is_a_duplicate_column(self):
        header = [*dbcan.EVIDENCE_COLUMNS, "dbcan_ec"]  # dbcan_ec is the combined name of "ec"
        path = self.write("e.tsv", "\t".join(header) + "\n" + "\t".join(["a"] * len(header)) + "\n")
        with self.assertRaisesRegex(ValueError, "Duplicate columns"):
            dbcan.read_evidence(path, ["a"])


if __name__ == "__main__":
    unittest.main()
