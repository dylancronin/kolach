"""Unit tests for per-genome QC summary output (`annotations/kolach_genome_summary.tsv`)."""
import csv
import json
import os
from pathlib import Path
import shutil
import subprocess
import tempfile
import unittest
import warnings

from kolach.run.layout import GENOME_SUMMARY, output_path
from kolach.run.manifest import output_records
from kolach.run.summary import CONSENSUS_LEVEL_ORDER, write_genome_summary


class TestGenomeSummary(unittest.TestCase):
    def setUp(self):
        self.tmp = tempfile.TemporaryDirectory()
        self.root = Path(self.tmp.name)

    def tearDown(self):
        self.tmp.cleanup()

    def test_single_genome_summary_without_dbcan_or_specialisations(self):
        out = self.root / "run_single"
        (out / "annotations").mkdir(parents=True)
        (out / "annotations" / "kolach_annotations.tsv").write_text(
            "gene_id\taccepted_ko\tconsensus_level\n"
            "g1\tK00001\tunanimous\n"
            "g2\tK00002\tsingle_tool\n"
            "g3\t-\tunannotated\n",
            encoding="utf-8",
        )

        written = write_genome_summary(out, include_specialisations=False, genome_id="mag_alpha")
        self.assertEqual(written, output_path(out, GENOME_SUMMARY))
        self.assertTrue(written.is_file())

        with open(written, encoding="utf-8", newline="") as handle:
            rows = list(csv.DictReader(handle, delimiter="\t"))
        self.assertEqual(len(rows), 1)
        row = rows[0]
        self.assertEqual(row["genome"], "mag_alpha")
        self.assertEqual(row["total_genes"], "3")
        self.assertEqual(row["annotated_genes"], "2")
        self.assertEqual(row["annotated_pct"], "66.67")
        self.assertEqual(row["unanimous"], "1")
        self.assertEqual(row["single_tool"], "1")
        self.assertEqual(row["unannotated"], "1")
        self.assertEqual(row["majority"], "0")
        self.assertNotIn("dbcan_genes", row)
        self.assertNotIn("called_kegg_modules", row)

    @unittest.skipUnless(shutil.which("snakemake"), "Snakemake is not installed")
    def test_summary_workflow_uses_the_supplied_fasta_name(self):
        fasta = self.root / "actual.faa"
        fasta.write_text(">g1\nMK\n", encoding="utf-8")
        alias = self.root / "sample.faa"
        alias.symlink_to(fasta)
        metadata = self.root / "metadata.tsv"
        metadata.write_text("genome\tgroup\nsample\tA\n", encoding="utf-8")
        out = self.root / "run"
        annotations = out / "annotations" / "kolach_annotations.tsv"
        annotations.parent.mkdir(parents=True)
        annotations.write_text("gene_id\taccepted_ko\tconsensus_level\ng1\tK00001\tsingle_tool\n", encoding="utf-8")
        config = self.root / "config.json"
        config.write_text(json.dumps({"protein_fasta": str(alias), "metadata": str(metadata),
                                      "database_dir": str(self.root / "db"), "output_dir": str(out),
                                      "databases": ["kofam"]}), encoding="utf-8")
        src = Path(__file__).resolve().parents[1] / "src"
        summary = output_path(out, GENOME_SUMMARY)
        result = subprocess.run(
            ["snakemake", "-s", str(src / "kolach/workflows/annotate.smk"), "--cores", "1",
             "--configfile", str(config), "--allowed-rules", "summarize_genomes", "--", str(summary)],
            cwd=self.root, capture_output=True, text=True,
            env={**os.environ, "PYTHONPATH": str(src), "XDG_CACHE_HOME": str(self.root / "cache")},
        )
        self.assertEqual(result.returncode, 0, result.stdout + result.stderr)
        with summary.open(encoding="utf-8", newline="") as handle:
            row = next(csv.DictReader(handle, delimiter="\t"))
        self.assertEqual((row["genome"], row["group"]), ("sample", "A"))

    def test_multi_genome_summary_with_dbcan_specialisations_and_metadata(self):
        out = self.root / "run_multi"
        (out / "annotations").mkdir(parents=True)
        (out / "metabolism").mkdir(parents=True)
        (out / "annotations" / "kolach_annotations.tsv").write_text(
            "gene_id\tgenome\tsource_gene_id\taccepted_ko\tconsensus_level\tdbcan_id\n"
            "mag_a__g1\tmag_a\tg1\tK00001\tunanimous\tGH13\n"
            "mag_a__g2\tmag_a\tg2\t-\tunannotated\t-\n"
            "mag_b__g1\tmag_b\tg1\tK00002\tmajority\tGH5;CBM2\n"
            "mag_b__g2\tmag_b\tg2\tK00003\tconflict_priority\tGT2\n",
            encoding="utf-8",
        )
        (out / "metabolism" / "kolach_kegg_modules.tsv").write_text(
            "genome\tmodule_id\tcalled\n"
            "mag_a\tM00001\tTrue\n"
            "mag_a\tM00002\tFalse\n"
            "mag_b\tM00001\tTrue\n"
            "mag_b\tM00003\tTrue\n",
            encoding="utf-8",
        )
        (out / "metabolism" / "kolach_metabolic_pathways.tsv").write_text(
            "genome\tpathway\tcalled\n"
            "mag_a\tp1\tTrue\n"
            "mag_b\tp1\tFalse\n",
            encoding="utf-8",
        )
        (out / "metabolism" / "kolach_cazy_substrates.tsv").write_text(
            "genome\tsubstrate\tcalled\n"
            "mag_b\tcellulose\tTrue\n",
            encoding="utf-8",
        )
        meta = self.root / "meta.tsv"
        meta.write_text(
            "genome\thabitat\tcompleteness\n"
            "mag_a\tsoil\t98.5\n",
            encoding="utf-8",
        )

        with warnings.catch_warnings():
            warnings.simplefilter("ignore", UserWarning)
            written = write_genome_summary(
                out,
                include_specialisations=True,
                genome_order=["mag_b", "mag_a"],
                metadata_path=meta,
            )

        with open(written, encoding="utf-8", newline="") as handle:
            reader = csv.DictReader(handle, delimiter="\t")
            columns = reader.fieldnames
            rows = list(reader)

        self.assertEqual(
            columns,
            [
                "genome",
                "total_genes",
                "annotated_genes",
                "annotated_pct",
                *CONSENSUS_LEVEL_ORDER,
                "dbcan_genes",
                "called_kegg_modules",
                "called_emerge_pathways",
                "called_cazy_substrates",
                "habitat",
                "completeness",
            ],
        )
        # Preserves genome_order: mag_b then mag_a.
        self.assertEqual([r["genome"] for r in rows], ["mag_b", "mag_a"])
        b_row, a_row = rows
        self.assertEqual((b_row["total_genes"], b_row["annotated_genes"], b_row["annotated_pct"]), ("2", "2", "100.00"))
        self.assertEqual((b_row["majority"], b_row["conflict_priority"]), ("1", "1"))
        self.assertEqual(b_row["dbcan_genes"], "2")
        self.assertEqual((b_row["called_kegg_modules"], b_row["called_emerge_pathways"], b_row["called_cazy_substrates"]), ("2", "0", "1"))
        self.assertEqual((b_row["habitat"], b_row["completeness"]), ("-", "-"))

        self.assertEqual((a_row["total_genes"], a_row["annotated_genes"], a_row["annotated_pct"]), ("2", "1", "50.00"))
        self.assertEqual((a_row["unanimous"], a_row["unannotated"]), ("1", "1"))
        self.assertEqual(a_row["dbcan_genes"], "1")
        self.assertEqual((a_row["called_kegg_modules"], a_row["called_emerge_pathways"], a_row["called_cazy_substrates"]), ("1", "1", "0"))
        self.assertEqual((a_row["habitat"], a_row["completeness"]), ("soil", "98.5"))

    def test_manifest_output_records_includes_genome_summary(self):
        out = self.root / "manifest_run"
        (out / "annotations").mkdir(parents=True)
        summary_file = output_path(out, GENOME_SUMMARY)
        summary_file.write_text("genome\ttotal_genes\nmag1\t1\n", encoding="utf-8")
        cfg = {"output_dir": str(out), "databases": ["kofam"]}
        single_records = output_records(cfg, [{"name": "mag1", "fasta": "a.faa"}], predicted_genes=False)
        multi_records = output_records(
            cfg,
            [{"name": "mag1", "fasta": "a.faa"}, {"name": "mag2", "fasta": "b.faa"}],
            predicted_genes=False,
        )
        self.assertIn("annotations/kolach_genome_summary.tsv", single_records)
        self.assertIsNotNone(single_records["annotations/kolach_genome_summary.tsv"])
        self.assertIn("annotations/kolach_genome_summary.tsv", multi_records)
        self.assertIsNotNone(multi_records["annotations/kolach_genome_summary.tsv"])


if __name__ == "__main__":
    unittest.main()
