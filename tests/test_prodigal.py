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

    def test_meta_defaults_and_translation_table_options(self):
        genome = self.root / "meta_opts.fna"
        genome.write_text(f">c1\n{SYNTHETIC_ORF}\n>c2\n{SYNTHETIC_ORF_2}\n")

        p_default = self.root / "default.faa"
        p_explicit = self.root / "explicit.faa"
        p_auto = self.root / "auto.faa"
        p_t11 = self.root / "t11.faa"
        p_t4 = self.root / "t4.faa"

        prodigal.predict_genes(genome, p_default, threads=2)
        prodigal.predict_genes(genome, p_explicit, threads=2, mode="meta", translation_table=None, closed_ends=False)
        prodigal.predict_genes(genome, p_auto, threads=2, mode="meta", translation_table="auto", closed_ends=False)
        prodigal.predict_genes(genome, p_t11, threads=2, mode="meta", translation_table=11)
        prodigal.predict_genes(genome, p_t4, threads=2, mode="meta", translation_table=4)

        self.assertEqual(p_default.read_text(), p_explicit.read_text())
        self.assertEqual(p_default.read_text(), p_auto.read_text())
        self.assertIn(">c1_1", p_t11.read_text())
        self.assertIn(">c1_1", p_t4.read_text())

    def test_single_mode_and_translation_tables_and_thread_independence(self):
        # Single-mode training needs >= 20,000 bp; build a ~24 kb synthetic genome with clean ORFs.
        long_orf = "ATG" + ("AAACCCGGGTTT" * 40) + "TAA"  # 486 bp
        spacer = "ATATATATATATATATATAT"
        contig_a = (long_orf + spacer) * 25
        contig_b = (long_orf + spacer) * 25
        genome = self.root / "single.fna"
        genome.write_text(f">c1\n{contig_a}\n>c2\n{contig_b}\n")

        p1 = self.root / "s1.faa"
        p4 = self.root / "s4.faa"
        p25 = self.root / "s25.faa"
        prodigal.predict_genes(genome, p1, threads=1, mode="single", translation_table=11)
        prodigal.predict_genes(genome, p4, threads=4, mode="single", translation_table=None)
        prodigal.predict_genes(genome, p25, threads=2, mode="single", translation_table=25)

        self.assertEqual(p1.read_text(), p4.read_text())
        self.assertIn(">c1_1", p1.read_text())
        self.assertIn(">c2_1", p1.read_text())
        self.assertIn(">c1_1", p25.read_text())

    def test_closed_ends_blocks_edge_partial_genes(self):
        # A 360 bp coding frame with no start or stop codon runs off both contig edges.
        edge_orf = "AAACCCGGGTTT" * 30
        genome = self.root / "edge.fna"
        genome.write_text(f">c1\n{edge_orf}\n")

        open_faa = self.root / "open.faa"
        prodigal.predict_genes(genome, open_faa, mode="meta", closed_ends=False)
        self.assertIn(">c1_1", open_faa.read_text())

        closed_faa = self.root / "closed.faa"
        with self.assertRaisesRegex(ValueError, "predicted no proteins"):
            prodigal.predict_genes(genome, closed_faa, mode="meta", closed_ends=True)
        self.assertFalse(closed_faa.exists())

    def test_invalid_mode_and_translation_table_options(self):
        genome = self.root / "g.fna"
        genome.write_text(f">c1\n{SYNTHETIC_ORF}\n")
        with self.assertRaisesRegex(ValueError, "Unsupported prodigal mode"):
            prodigal.predict_genes(genome, self.root / "o.faa", mode="bad")
        with self.assertRaisesRegex(ValueError, "Unsupported translation table"):
            prodigal.predict_genes(genome, self.root / "o.faa", translation_table=99)
        with self.assertRaisesRegex(ValueError, "not available in 'meta' mode"):
            prodigal.predict_genes(genome, self.root / "o.faa", mode="meta", translation_table=25)
        with self.assertRaisesRegex(ValueError, "only supported in 'meta' mode"):
            prodigal.predict_genes(genome, self.root / "o.faa", mode="single", translation_table="auto")
        # Too short for single-mode training (<20,000 bp) raises a clear ValueError.
        with self.assertRaisesRegex(ValueError, "single-mode training failed"):
            prodigal.predict_genes(genome, self.root / "o.faa", mode="single", translation_table=11)


if __name__ == "__main__":
    unittest.main()
