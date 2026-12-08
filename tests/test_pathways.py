"""Unit tests for kolach.kegg.pathways KEGG hierarchy parsing and pathway annotation."""
import gzip
import io
import json
from pathlib import Path
import tempfile
import unittest

import polars as pl

from kolach.kegg.pathways import parse_kegg_hierarchy, annotate_pathways


class TestPathways(unittest.TestCase):
    def setUp(self):
        self.temp_dir = tempfile.TemporaryDirectory()
        self.tmp = Path(self.temp_dir.name)

        # Create a mock ko00001.json
        self.mock_hierarchy = {
            "name": "ko00001",
            "children": [
                {
                    "name": "09100 Metabolism",
                    "children": [
                        {
                            "name": "09101 Carbohydrate metabolism",
                            "children": [
                                {
                                    "name": "00010 Glycolysis / Gluconeogenesis [PATH:ko00010]",
                                    "children": [
                                        {"name": "K00844  HK, glk; hexokinase [EC:2.7.1.1]"},
                                        {"name": "K00001  E1.1.1.1, adh; alcohol dehydrogenase [EC:1.1.1.1]"},
                                    ],
                                }
                            ],
                        }
                    ],
                },
                {
                    "name": "09180 Brite Hierarchies",
                    "children": [
                        {
                            "name": "09183 Protein families: signaling and cellular processes",
                            "children": [
                                {
                                    "name": "02000 Transporters [BR:ko02000]",
                                    "children": [
                                        {"name": "K05559  mnhA; multicomponent K+:H+ antiporter subunit A"}
                                    ],
                                }
                            ],
                        }
                    ],
                },
            ],
        }

        self.json_path = self.tmp / "ko00001.json"
        with open(self.json_path, "w", encoding="utf-8") as f:
            json.dump(self.mock_hierarchy, f)

    def tearDown(self):
        self.temp_dir.cleanup()

    def test_parse_kegg_hierarchy(self):
        mapping = parse_kegg_hierarchy(self.json_path)

        self.assertIn("K00844", mapping)
        self.assertEqual(mapping["K00844"]["category"], "09100 Metabolism")
        self.assertEqual(mapping["K00844"]["subcategory"], "09101 Carbohydrate metabolism")
        self.assertEqual(mapping["K00844"]["pathway"], "00010 Glycolysis / Gluconeogenesis")

        self.assertIn("K05559", mapping)
        self.assertEqual(mapping["K05559"]["category"], "09180 Brite Hierarchies")
        self.assertEqual(mapping["K05559"]["subcategory"], "09183 Protein families: signaling and cellular processes")
        self.assertEqual(mapping["K05559"]["pathway"], "02000 Transporters")

    def test_annotate_pathways(self):
        tsv_content = (
            "gene_id\taccepted_ko\tdefinition\n"
            "gene_1\tK00844\thexokinase\n"
            "gene_2\tK05559\tantiporter\n"
            "gene_3\t-\t-\n"
            "gene_4\tK99999\tunknown\n"
        )
        in_tsv = self.tmp / "annotations.tsv"
        in_tsv.write_text(tsv_content, encoding="utf-8")

        out_tsv = self.tmp / "annotated.tsv"
        df = annotate_pathways(
            annotation_table=in_tsv,
            output_tsv=out_tsv,
            database_dir=self.tmp,
            ko_col="accepted_ko",
            verbose=False,
        )

        self.assertTrue(out_tsv.is_file())
        self.assertIn("kegg_brite_category", df.columns)
        self.assertIn("kegg_brite_subcategory", df.columns)
        self.assertIn("kegg_brite_pathway", df.columns)

        # Check column ordering: kegg_brite_category, kegg_brite_subcategory, kegg_brite_pathway right after definition
        cols = list(df.columns)
        def_idx = cols.index("definition")
        self.assertEqual(cols[def_idx + 1], "kegg_brite_category")
        self.assertEqual(cols[def_idx + 2], "kegg_brite_subcategory")
        self.assertEqual(cols[def_idx + 3], "kegg_brite_pathway")

        # Row 1 (K00844)
        row1 = df.filter(pl.col("gene_id") == "gene_1").row(0, named=True)
        self.assertEqual(row1["kegg_brite_category"], "09100 Metabolism")
        self.assertEqual(row1["kegg_brite_subcategory"], "09101 Carbohydrate metabolism")
        self.assertEqual(row1["kegg_brite_pathway"], "00010 Glycolysis / Gluconeogenesis")

        # Row 3 (unannotated)
        row3 = df.filter(pl.col("gene_id") == "gene_3").row(0, named=True)
        self.assertEqual(row3["kegg_brite_category"], "-")
        self.assertEqual(row3["kegg_brite_subcategory"], "-")
        self.assertEqual(row3["kegg_brite_pathway"], "-")

        # Row 4 (unknown KO not in hierarchy)
        row4 = df.filter(pl.col("gene_id") == "gene_4").row(0, named=True)
        self.assertEqual(row4["kegg_brite_category"], "-")
        self.assertEqual(row4["kegg_brite_subcategory"], "-")
        self.assertEqual(row4["kegg_brite_pathway"], "-")

    def test_gzip_input_and_output_match_plain_tsv(self):
        contents = b'gene_id\taccepted_ko\tdefinition\nNA\tK00844\t"literal\tdefinition"\n'
        plain_input = self.tmp / "annotations.tsv"
        plain_output = self.tmp / "pathways.tsv"
        gzip_input = self.tmp / "annotations.tsv.gz"
        gzip_output = self.tmp / "pathways.tsv.gz"
        plain_input.write_bytes(contents)
        gzip_input.write_bytes(gzip.compress(contents))
        annotate_pathways(plain_input, plain_output, self.tmp, verbose=False)
        annotate_pathways(gzip_input, gzip_output, self.tmp, verbose=False)
        self.assertEqual(gzip.decompress(gzip_output.read_bytes()), plain_output.read_bytes())

    def test_reannotate_existing_table(self):
        tsv_content = (
            "gene_id\taccepted_ko\tdefinition\tcategory\tsubcategory\tpathway\n"
            "gene_1\tK00844\thexokinase\told_cat\told_subcat\told_pathway\n"
        )
        in_tsv = self.tmp / "already_annotated.tsv"
        in_tsv.write_text(tsv_content, encoding="utf-8")

        out_tsv = self.tmp / "reannotated.tsv"
        df = annotate_pathways(
            annotation_table=in_tsv,
            output_tsv=out_tsv,
            database_dir=self.tmp,
            ko_col="accepted_ko",
            verbose=False,
        )

        row1 = df.filter(pl.col("gene_id") == "gene_1").row(0, named=True)
        self.assertNotIn("category", df.columns)
        self.assertEqual(row1["kegg_brite_category"], "09100 Metabolism")
        self.assertEqual(row1["kegg_brite_subcategory"], "09101 Carbohydrate metabolism")
        self.assertEqual(row1["kegg_brite_pathway"], "00010 Glycolysis / Gluconeogenesis")

    def test_is_valid_hierarchy_json(self):
        from kolach.kegg.pathways import is_valid_hierarchy_json

        # Valid file
        self.assertTrue(is_valid_hierarchy_json(self.json_path))

        # Missing file
        self.assertFalse(is_valid_hierarchy_json(self.tmp / "nonexistent.json"))

        # Empty file
        empty = self.tmp / "empty.json"
        empty.write_text("", encoding="utf-8")
        self.assertFalse(is_valid_hierarchy_json(empty))

        # Corrupt / invalid json
        corrupt = self.tmp / "corrupt.json"
        corrupt.write_text("<html>403 Forbidden</html>", encoding="utf-8")
        self.assertFalse(is_valid_hierarchy_json(corrupt))

        # JSON without children
        no_children = self.tmp / "no_children.json"
        no_children.write_text('{"name": "test"}', encoding="utf-8")
        self.assertFalse(is_valid_hierarchy_json(no_children))

    def test_literal_na_values_survive_round_trip(self):
        in_tsv = self.tmp / "na.tsv"
        in_tsv.write_text(
            "gene_id\taccepted_ko\tdefinition\n"
            "NA\tK00844\tNone\n"
            "nan\t-\t\n",
            encoding="utf-8",
        )
        out_tsv = self.tmp / "na_out.tsv"
        annotate_pathways(in_tsv, out_tsv, self.tmp, verbose=False)
        lines = out_tsv.read_text(encoding="utf-8").splitlines()
        self.assertTrue(lines[1].startswith("NA\tK00844\tNone\t09100 Metabolism\t"))
        self.assertEqual(lines[2], "nan\t-\t\t-\t-\t-")

    def test_ko_in_multiple_pathways_is_merged(self):
        hierarchy = json.loads(self.json_path.read_text(encoding="utf-8"))
        hierarchy["children"][1]["children"][0]["children"][0]["children"].append(
            {"name": "K00844  HK; hexokinase"})
        self.json_path.write_text(json.dumps(hierarchy), encoding="utf-8")
        mapping = parse_kegg_hierarchy(self.json_path)
        self.assertEqual(mapping["K00844"]["category"], "09100 Metabolism; 09180 Brite Hierarchies")
        self.assertEqual(mapping["K00844"]["pathway"], "00010 Glycolysis / Gluconeogenesis; 02000 Transporters")

    def test_failed_download_leaves_no_partial_file(self):
        from unittest import mock
        from kolach.utils import download
        from kolach.kegg import pathways

        db = self.tmp / "fresh_db"

        class Broken(io.BytesIO):
            def read(self, *args):
                raise OSError("connection reset")

        with mock.patch.object(download, "urlopen", return_value=Broken()):
            with self.assertRaises(RuntimeError):
                pathways.download_kegg_hierarchy(db, verbose=False)
        self.assertEqual(list(db.iterdir()), [])

        payload = json.dumps(self.mock_hierarchy).encode()
        with mock.patch.object(download, "urlopen", return_value=io.BytesIO(payload)) as fake:
            path = pathways.download_kegg_hierarchy(db, verbose=False)
        self.assertEqual(path.read_bytes(), payload)
        self.assertEqual([p.name for p in db.iterdir()], ["ko00001.json"])
        self.assertTrue(fake.call_args[0][0].get_header("User-agent").startswith("kolach"))

    def test_strict_ko_regex_validation(self):
        # Tokens like K1234, K123456, Kabcde should not match or get annotated
        tsv_content = (
            "gene_id\taccepted_ko\tdefinition\n"
            "gene_1\tK00844\thexokinase\n"
            "gene_2\tK0084\ttruncated_ko\n"
            "gene_3\tK008444\tlong_ko\n"
            "gene_4\tKABCDE\talphabetic\n"
        )
        in_tsv = self.tmp / "invalid_kos.tsv"
        in_tsv.write_text(tsv_content, encoding="utf-8")

        out_tsv = self.tmp / "invalid_annotated.tsv"
        df = annotate_pathways(
            annotation_table=in_tsv,
            output_tsv=out_tsv,
            database_dir=self.tmp,
            ko_col="accepted_ko",
            verbose=False,
        )

        row1 = df.filter(pl.col("gene_id") == "gene_1").row(0, named=True)
        self.assertEqual(row1["kegg_brite_category"], "09100 Metabolism")

        for bad_id in ["gene_2", "gene_3", "gene_4"]:
            row = df.filter(pl.col("gene_id") == bad_id).row(0, named=True)
            self.assertEqual(row["kegg_brite_category"], "-")
            self.assertEqual(row["kegg_brite_subcategory"], "-")
            self.assertEqual(row["kegg_brite_pathway"], "-")


if __name__ == "__main__":
    unittest.main()
