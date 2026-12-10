"""Unit tests for minimal genome-sheet input (`kolach.run.genomes.load_genome_sheet`)."""
from pathlib import Path
import tempfile
import unittest

from kolach.run.genomes import load_genome_sheet


class TestGenomeSheet(unittest.TestCase):
    def setUp(self):
        self.tmp = tempfile.TemporaryDirectory()
        self.root = Path(self.tmp.name)
        self.fastas = self.root / "fastas"
        self.fastas.mkdir()
        self.g1 = self.fastas / "bin1.fna"
        self.g2 = self.fastas / "bin2.fna"
        self.p1 = self.fastas / "bin1.faa"
        self.g1.write_text(">c1\nATG\n", encoding="utf-8")
        self.g2.write_text(">c1\nATG\n", encoding="utf-8")
        self.p1.write_text(">g1\nMK\n", encoding="utf-8")

    def tearDown(self):
        self.tmp.cleanup()

    def test_single_and_multi_row_genome_and_protein_sheets_resolve_relative_paths(self):
        sheet_dir = self.root / "sheets"
        sheet_dir.mkdir()

        single_genome = sheet_dir / "single_genome.tsv"
        single_genome.write_text("genome\tgenome_fasta\nmag_one\t../fastas/bin1.fna\n", encoding="utf-8")
        genomes, input_type = load_genome_sheet(single_genome)
        self.assertEqual(input_type, "genome")
        self.assertEqual(genomes, [{"name": "mag_one", "fasta": str(self.g1.resolve())}])

        multi_genome = sheet_dir / "multi_genome.tsv"
        multi_genome.write_text(
            f"genome\tgenome_fasta\tnotes\n"
            f"mag_one\t../fastas/bin1.fna\tok\n"
            f"mag_two\t{self.g2.resolve()}\tabs\n",
            encoding="utf-8",
        )
        genomes, input_type = load_genome_sheet(multi_genome)
        self.assertEqual(input_type, "genome")
        self.assertEqual(
            genomes,
            [
                {"name": "mag_one", "fasta": str(self.g1.resolve())},
                {"name": "mag_two", "fasta": str(self.g2.resolve())},
            ],
        )

        protein_sheet = sheet_dir / "protein.tsv"
        protein_sheet.write_text("genome\tprotein_fasta\nprot_one\t../fastas/bin1.faa\n", encoding="utf-8")
        genomes, input_type = load_genome_sheet(protein_sheet)
        self.assertEqual(input_type, "protein")
        self.assertEqual(genomes, [{"name": "prot_one", "fasta": str(self.p1.resolve())}])

    def test_rejects_invalid_schemas_names_and_missing_files(self):
        with self.assertRaises(FileNotFoundError):
            load_genome_sheet(self.root / "missing.tsv")

        # Mixed genome_fasta and protein_fasta columns.
        mixed = self.root / "mixed.tsv"
        mixed.write_text(f"genome\tgenome_fasta\tprotein_fasta\nm1\t{self.g1}\t{self.p1}\n", encoding="utf-8")
        with self.assertRaisesRegex(ValueError, "not both"):
            load_genome_sheet(mixed)

        # Missing genome column.
        no_genome = self.root / "no_genome.tsv"
        no_genome.write_text(f"sample\tgenome_fasta\nm1\t{self.g1}\n", encoding="utf-8")
        with self.assertRaisesRegex(ValueError, "missing required column 'genome'"):
            load_genome_sheet(no_genome)

        # Missing FASTA column.
        no_fasta = self.root / "no_fasta.tsv"
        no_fasta.write_text("genome\tother\nm1\tx\n", encoding="utf-8")
        with self.assertRaisesRegex(ValueError, "either a 'genome_fasta' or 'protein_fasta'"):
            load_genome_sheet(no_fasta)

        # Empty sheet (header only).
        empty = self.root / "empty.tsv"
        empty.write_text("genome\tgenome_fasta\n", encoding="utf-8")
        with self.assertRaisesRegex(ValueError, "no genome rows"):
            load_genome_sheet(empty)

        # Duplicate genome names.
        dup = self.root / "dup.tsv"
        dup.write_text(f"genome\tgenome_fasta\nm1\t{self.g1}\nm1\t{self.g2}\n", encoding="utf-8")
        with self.assertRaisesRegex(ValueError, "Duplicate genome name 'm1'"):
            load_genome_sheet(dup)

        # Invalid genome names (leading dot, whitespace, brace, path separator).
        for bad_name in (".hidden", "mag 1", "mag{1}", "dir/mag1", "-"):
            bad = self.root / "bad_name.tsv"
            bad.write_text(f"genome\tgenome_fasta\n{bad_name}\t{self.g1}\n", encoding="utf-8")
            with self.assertRaisesRegex(ValueError, "cannot be used"):
                load_genome_sheet(bad)

        # The same FASTA under two names (also through a relative path).
        twice = self.root / "twice.tsv"
        twice.write_text(f"genome\tgenome_fasta\nm1\t{self.g1}\nm2\t{self.g1.relative_to(self.root)}\n", encoding="utf-8")
        with self.assertRaisesRegex(ValueError, "listed twice"):
            load_genome_sheet(twice)

        # Missing target FASTA file.
        missing_fasta = self.root / "missing_fasta.tsv"
        missing_fasta.write_text("genome\tgenome_fasta\nm1\tdoes_not_exist.fna\n", encoding="utf-8")
        with self.assertRaisesRegex(FileNotFoundError, "FASTA file not found"):
            load_genome_sheet(missing_fasta)


if __name__ == "__main__":
    unittest.main()
