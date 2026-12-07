"""Unit tests for kolach.methods.prodigal (pyrodigal gene prediction)."""
import gzip
from pathlib import Path
import tempfile
import unittest
from unittest import mock

from kolach.methods import prodigal
from kolach.report.genome_layout import read_gff


# A 360 bp synthetic ORF (120 codons) that pyrodigal meta mode reliably calls as a CDS.
SYNTHETIC_ORF = "ATGAAACCCGGGTTTTAA" * 20
SYNTHETIC_ORF_2 = "ATGAAACCCGGGTTTTAA" * 15


class TestPyrodigal(unittest.TestCase):
    def setUp(self):
        self.tmp = tempfile.TemporaryDirectory()
        self.root = Path(self.tmp.name)

    def tearDown(self):
        self.tmp.cleanup()

    def test_check_dependencies_requires_pyrodigal(self):
        with mock.patch.dict("sys.modules", {"pyrodigal": None}):
            with self.assertRaisesRegex(ImportError, "pyrodigal"):
                prodigal.check_dependencies()

    def test_predict_genes_writes_faa_fna_gff_and_handles_gzip(self):
        genome = self.root / "genome.fna"
        genome.write_text(f">contig1 first contig\n{SYNTHETIC_ORF}\n>contig2 second\n{SYNTHETIC_ORF_2}\n")
        proteins = self.root / "out" / "prodigal_proteins.faa"
        fna = self.root / "out" / "prodigal_genes.fna"
        gff = self.root / "out" / "prodigal_genes.gff"

        result = prodigal.predict_genes(
            genome, proteins, gff_output=gff, fna_output=fna, threads=2, chunksize=50
        )
        self.assertEqual(result, proteins.resolve())

        faa_text = proteins.read_text(encoding="utf-8")
        self.assertIn(">contig1_1", faa_text)
        self.assertIn(">contig2_1", faa_text)
        # No terminal '*' stop codons in protein sequences (DeepKOALA maps '*' to <unk>).
        for line in faa_text.splitlines():
            if not line.startswith(">"):
                self.assertNotIn("*", line)

        fna_text = fna.read_text(encoding="utf-8")
        self.assertIn(">contig1_1", fna_text)
        self.assertIn(">contig2_1", fna_text)

        gff_text = gff.read_text(encoding="utf-8")
        self.assertEqual(gff_text.count("##gff-version"), 1)
        self.assertEqual(gff_text.count("# Sequence Data:"), 2)

        # Verify GFF compatibility with report/genome_layout.py.
        lengths, genes = read_gff(gff)
        self.assertEqual(lengths, {"contig1": len(SYNTHETIC_ORF), "contig2": len(SYNTHETIC_ORF_2)})
        self.assertEqual([g[0] for g in genes], ["contig1", "contig2"])
        self.assertEqual([g[4][0] for g in genes], ["contig1_1", "contig2_1"])

        # Gzipped input produces identical proteins.
        gz_genome = self.root / "genome.fna.gz"
        with gzip.open(gz_genome, "wt", encoding="utf-8") as handle:
            handle.write(f">contig1 first contig\n{SYNTHETIC_ORF}\n>contig2 second\n{SYNTHETIC_ORF_2}\n")
        proteins_gz = self.root / "out_gz" / "prodigal_proteins.faa"
        prodigal.predict_genes(gz_genome, proteins_gz, threads=2)
        self.assertEqual(proteins_gz.read_text(encoding="utf-8"), faa_text)

    def test_predict_genes_is_thread_independent(self):
        genome = self.root / "multi.fna"
        genome.write_text(
            f">c1\n{SYNTHETIC_ORF}\n>c2\nNNNNNNNNNN\n>c3\n{SYNTHETIC_ORF_2}\n>c4\n{SYNTHETIC_ORF}\n"
        )
        p1, g1, f1 = self.root / "t1.faa", self.root / "t1.gff", self.root / "t1.fna"
        p4, g4, f4 = self.root / "t4.faa", self.root / "t4.gff", self.root / "t4.fna"
        prodigal.predict_genes(genome, p1, gff_output=g1, fna_output=f1, threads=1)
        prodigal.predict_genes(genome, p4, gff_output=g4, fna_output=f4, threads=4)
        self.assertEqual(p1.read_text(), p4.read_text())
        self.assertEqual(f1.read_text(), f4.read_text())
        self.assertEqual(g1.read_text(), g4.read_text())

    def test_predict_genes_rejects_invalid_inputs_and_empty_predictions(self):
        with self.assertRaises(FileNotFoundError):
            prodigal.predict_genes(self.root / "missing.fna", self.root / "p.faa")

        empty = self.root / "empty.fna"
        empty.write_text("")
        with self.assertRaisesRegex(ValueError, "contains no sequences"):
            prodigal.predict_genes(empty, self.root / "p.faa")

        empty_seq = self.root / "empty_seq.fna"
        empty_seq.write_text(">c1\n>c2\n" + SYNTHETIC_ORF + "\n")
        with self.assertRaisesRegex(ValueError, "empty sequence"):
            prodigal.predict_genes(empty_seq, self.root / "p.faa")

        dup_contig = self.root / "dup.fna"
        dup_contig.write_text(f">c1\n{SYNTHETIC_ORF}\n>c1\n{SYNTHETIC_ORF}\n")
        with self.assertRaisesRegex(ValueError, "duplicate contig ID"):
            prodigal.predict_genes(dup_contig, self.root / "p.faa")

        no_genes = self.root / "nogenes.fna"
        no_genes.write_text(">c1\nNNNNNNNNNN\n")
        out_faa = self.root / "nogenes.faa"
        with self.assertRaisesRegex(ValueError, "predicted no proteins"):
            prodigal.predict_genes(no_genes, out_faa)
        self.assertFalse(out_faa.exists())


if __name__ == "__main__":
    unittest.main()
