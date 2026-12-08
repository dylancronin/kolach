"""Unit tests for kolach.run.metadata."""

import json
from pathlib import Path
import tempfile
import unittest
import warnings

from kolach.metabolism.specialise import SPECIALISATION_COLUMNS
from kolach.run.metadata import (
    GenomeMetadata,
    join_genome_metadata,
    load_genome_metadata,
    metadata_for_report,
)


class TestGenomeMetadata(unittest.TestCase):
    def test_load_with_genome_column_and_special_values(self):
        with tempfile.TemporaryDirectory() as tmp:
            tsv = Path(tmp) / "meta.tsv"
            tsv.write_text(
                "genome\tcompleteness\tcontamination\tgtdb_taxonomy\n"
                "001\t98.5\t0.4\td__Bacteria;p__Proteobacteria;c__Gammaproteobacteria\n"
                "mag_2\t\t1.2\t   \n",
                encoding="utf-8",
            )
            meta = load_genome_metadata(tsv, reserved_columns=SPECIALISATION_COLUMNS)
            self.assertIsInstance(meta, GenomeMetadata)
            self.assertEqual(meta.id_column, "genome")
            self.assertEqual(meta.columns, ("completeness", "contamination", "gtdb_taxonomy"))
            self.assertEqual(
                meta.rows["001"],
                {
                    "completeness": "98.5",
                    "contamination": "0.4",
                    "gtdb_taxonomy": "d__Bacteria;p__Proteobacteria;c__Gammaproteobacteria",
                },
            )
            # Empty and whitespace-only cells normalize to '-'
            self.assertEqual(
                meta.rows["mag_2"],
                {"completeness": "-", "contamination": "1.2", "gtdb_taxonomy": "-"},
            )
            self.assertEqual(len(meta.sha256), 64)

    def test_load_uses_first_column_when_genome_absent(self):
        with tempfile.TemporaryDirectory() as tmp:
            tsv = Path(tmp) / "checkm2.tsv"
            tsv.write_text(
                "Name\tCompleteness\tContamination\n"
                "binA\t95.0\t2.1\n",
                encoding="utf-8",
            )
            meta = load_genome_metadata(tsv)
            self.assertEqual(meta.id_column, "Name")
            self.assertEqual(meta.columns, ("Completeness", "Contamination"))
            self.assertEqual(meta.rows["binA"]["Completeness"], "95.0")

    def test_rejects_duplicate_genome_ids(self):
        with tempfile.TemporaryDirectory() as tmp:
            tsv = Path(tmp) / "dup.tsv"
            tsv.write_text(
                "genome\tcompleteness\n"
                "g1\t90\n"
                "g1\t91\n",
                encoding="utf-8",
            )
            with self.assertRaisesRegex(ValueError, "Duplicate genome ID"):
                load_genome_metadata(tsv)

    def test_rejects_empty_genome_id(self):
        with tempfile.TemporaryDirectory() as tmp:
            tsv = Path(tmp) / "empty_id.tsv"
            tsv.write_text(
                "genome\tcompleteness\n"
                "   \t90\n",
                encoding="utf-8",
            )
            with self.assertRaisesRegex(ValueError, "Empty genome ID"):
                load_genome_metadata(tsv)

    def test_rejects_reserved_column_collision(self):
        with tempfile.TemporaryDirectory() as tmp:
            tsv = Path(tmp) / "collide.tsv"
            tsv.write_text(
                "genome\tspecialisation\tcompleteness\n"
                "g1\tcustom\t99\n",
                encoding="utf-8",
            )
            with self.assertRaisesRegex(ValueError, "collide with reserved column"):
                load_genome_metadata(tsv, reserved_columns=SPECIALISATION_COLUMNS)

    def test_rejects_blank_column_name(self):
        with tempfile.TemporaryDirectory() as tmp:
            tsv = Path(tmp) / "blank_col.tsv"
            tsv.write_text("genome\t \n" "g1\t10\n", encoding="utf-8")
            with self.assertRaisesRegex(ValueError, "empty or whitespace-only column"):
                load_genome_metadata(tsv)

    def test_join_warns_on_missing_and_extra_genomes(self):
        with tempfile.TemporaryDirectory() as tmp:
            tsv = Path(tmp) / "meta.tsv"
            tsv.write_text(
                "genome\tcompleteness\ttaxonomy\n"
                "g1\t95.0\tBacteria\n"
                "g_extra\t80.0\tArchaea\n",
                encoding="utf-8",
            )
            meta = load_genome_metadata(tsv)
            with warnings.catch_warnings(record=True) as caught:
                warnings.simplefilter("always")
                joined = join_genome_metadata(["g1", "g2"], meta)
            messages = [str(w.message) for w in caught]
            self.assertEqual(len(messages), 2)
            self.assertTrue(any("missing from metadata" in m and "g2" in m for m in messages))
            self.assertTrue(any("not present in this run" in m and "g_extra" in m for m in messages))
            self.assertEqual(joined["g1"], {"completeness": "95.0", "taxonomy": "Bacteria"})
            self.assertEqual(joined["g2"], {"completeness": "-", "taxonomy": "-"})

    def test_metadata_for_report_json_serializable(self):
        with tempfile.TemporaryDirectory() as tmp:
            tsv = Path(tmp) / "meta.tsv"
            tsv.write_text(
                "genome\tcompleteness\n"
                "g1\t99.1\n",
                encoding="utf-8",
            )
            payload = metadata_for_report(["g1", "g2"], tsv, warn_unmatched=False)
            encoded = json.dumps(payload)
            decoded = json.loads(encoded)
            self.assertEqual(decoded["columns"], ["completeness"])
            self.assertEqual(decoded["genomes"], {"g1": {"completeness": "99.1"}, "g2": {"completeness": "-"}})

    def test_single_column_metadata_allowed(self):
        with tempfile.TemporaryDirectory() as tmp:
            tsv = Path(tmp) / "only_id.tsv"
            tsv.write_text("genome\ng1\n", encoding="utf-8")
            meta = load_genome_metadata(tsv)
            self.assertEqual(meta.columns, ())
            self.assertEqual(meta.rows, {"g1": {}})

    def test_whitespace_padded_genome_column_and_duplicate_trimmed_columns(self):
        with tempfile.TemporaryDirectory() as tmp:
            tsv = Path(tmp) / "padded.tsv"
            tsv.write_text(
                " other \t genome \t completeness \n"
                "x\tg1\t95.5\n",
                encoding="utf-8",
            )
            meta = load_genome_metadata(tsv)
            self.assertEqual(meta.id_column, "genome")
            self.assertEqual(meta.columns, ("other", "completeness"))
            self.assertEqual(meta.rows["g1"], {"other": "x", "completeness": "95.5"})

            dup_tsv = Path(tmp) / "dup_ws.tsv"
            dup_tsv.write_text(
                "genome\tcompleteness\t completeness \n"
                "g1\t95\t96\n",
                encoding="utf-8",
            )
            with self.assertRaisesRegex(ValueError, "duplicate column"):
                load_genome_metadata(dup_tsv)


if __name__ == "__main__":
    unittest.main()
