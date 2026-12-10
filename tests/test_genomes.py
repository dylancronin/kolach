"""Tests for kolach.run.genomes: input expansion, genome naming and protein combination."""
from pathlib import Path
import tempfile
import unittest

from kolach.run import genomes


class TestInputs(unittest.TestCase):
    def setUp(self):
        self.tmp = tempfile.TemporaryDirectory()
        self.dir = Path(self.tmp.name)

    def tearDown(self):
        self.tmp.cleanup()

    def test_directory_expands_to_sorted_fasta_files_only(self):
        bins = self.dir / "bins"
        bins.mkdir()
        for name in ("b.faa", "a.fna.gz", "notes.txt", "c.FASTA", "._b.faa"):
            (bins / name).write_text("")
        (bins / "sub.faa").mkdir()  # directories are not inputs, whatever their name
        expanded = genomes.expand_inputs([bins, self.dir / "x.faa"])
        self.assertEqual([path.name for path in expanded], ["a.fna.gz", "b.faa", "c.FASTA", "x.faa"])

    def test_directory_without_fasta_is_an_error(self):
        (self.dir / "readme.md").write_text("")
        with self.assertRaisesRegex(ValueError, "contains no FASTA files"):
            genomes.expand_inputs([self.dir])

    def test_missing_file_is_kept_for_the_caller_to_report(self):
        self.assertEqual(genomes.expand_inputs(["missing.faa"]), [Path("missing.faa")])

    def test_genome_names_must_be_unique_and_usable(self):
        named = genomes.name_genomes(["bins/mag_01.fna.gz", "other/mag_02.faa"])
        self.assertEqual([genome["name"] for genome in named], ["mag_01", "mag_02"])
        with self.assertRaisesRegex(ValueError, "Two input FASTAs give the genome name 'mag'"):
            genomes.name_genomes(["a/mag.faa", "b/mag.fna"])
        for bad in ("my mag.faa", "mag{1}.faa", "...fna", 'q"x.faa', "-.faa"):
            with self.assertRaisesRegex(ValueError, "cannot be used"):
                genomes.name_genomes([bad, "ok.faa"])
        with self.assertRaisesRegex(ValueError, "are the same FASTA"):
            genomes.name_genomes(["bins/mag.faa", "bins/../bins/mag.faa"])

    def test_prefixing_collisions_are_detected(self):
        genomes.check_combined_ids({"a": ["1", "2"], "b": ["1"]})
        with self.assertRaisesRegex(ValueError, "both become 'a__b__c'"):
            genomes.check_combined_ids({"a__b": ["c"], "a": ["b__c"]})


class TestCombineGenomes(unittest.TestCase):
    def setUp(self):
        self.tmp = tempfile.TemporaryDirectory()
        self.dir = Path(self.tmp.name)

    def tearDown(self):
        self.tmp.cleanup()

    def run_dir(self, name, files):
        directory = self.dir / "genomes" / name
        directory.mkdir(parents=True)
        for file_name, text in files.items():
            (directory / file_name).write_text(text, newline="")
        return directory

    def test_gene_tables_are_prefixed_and_genome_tables_concatenated(self):
        header = "gene_id\taccepted_ko\tdefinition\n"
        a = self.run_dir("A", {"kolach_annotations.tsv": header + "g1\tK00001\tx\ng2\t-\t\n",
                               "kolach_evidence.tsv": "gene_id\tko\ng1\tK00001\n",
                               "kolach_specialisations.tsv": "genome\tspecialisation\nA\tnone\n"})
        b = self.run_dir("B", {"kolach_annotations.tsv": header + '"g""1"\tK00002\ty\n',
                               "kolach_evidence.tsv": "gene_id\tko\n",
                               "kolach_specialisations.tsv": "genome\tspecialisation\nB\tcopiotroph\n"})
        genomes.combine_genomes(["A", "B"], [a, b], self.dir,
                                ["kolach_annotations.tsv", "kolach_evidence.tsv", "kolach_specialisations.tsv"])
        self.assertEqual((self.dir / "kolach_annotations.tsv").read_text(),
                         'gene_id\tgenome\tsource_gene_id\taccepted_ko\tdefinition\n'
                         'A__g1\tA\tg1\tK00001\tx\n'
                         'A__g2\tA\tg2\t-\t\n'
                         '"B__g""1"\tB\t"g""1"\tK00002\ty\n')
        self.assertEqual((self.dir / "kolach_evidence.tsv").read_text(),
                         "gene_id\tgenome\tsource_gene_id\tko\nA__g1\tA\tg1\tK00001\n")
        self.assertEqual((self.dir / "kolach_specialisations.tsv").read_text(),
                         "genome\tspecialisation\nA\tnone\nB\tcopiotroph\n")
        self.assertFalse((self.dir / "kolach_gene_genome_map.tsv").exists())
        # Per-genome tables are left as each genome's own run wrote them.
        self.assertEqual((a / "kolach_annotations.tsv").read_text(), header + "g1\tK00001\tx\ng2\t-\t\n")

    def test_records_split_only_at_newlines_outside_quotes(self):
        text = 'gene_id\tdefinition\ng1\tfoo\u2028bar\x0cbaz\ng2\t"two\nlines"\ng3\tlast'
        a = self.run_dir("A", {"kolach_annotations.tsv": text})
        b = self.run_dir("B", {"kolach_annotations.tsv": "gene_id\tdefinition\ng1\tx\n"})
        genomes.combine_genomes(["A", "B"], [a, b], self.dir, ["kolach_annotations.tsv"])
        self.assertEqual((self.dir / "kolach_annotations.tsv").read_bytes().decode(),
                         'gene_id\tgenome\tsource_gene_id\tdefinition\n'
                         'A__g1\tA\tg1\tfoo\u2028bar\x0cbaz\n'
                         'A__g2\tA\tg2\t"two\nlines"\n'
                         'A__g3\tA\tg3\tlast\n'
                         'B__g1\tB\tg1\tx\n')
        self.assertFalse((self.dir / "kolach_gene_genome_map.tsv").exists())

    def test_rejects_mismatched_columns_and_prefix_collisions(self):
        a = self.run_dir("a__b", {"kolach_annotations.tsv": "gene_id\tko\nc\tK1\n"})
        b = self.run_dir("a", {"kolach_annotations.tsv": "gene_id\tko\nb__c\tK1\n"})
        with self.assertRaisesRegex(ValueError, "both become 'a__b__c'"):
            genomes.combine_genomes(["a__b", "a"], [a, b], self.dir, ["kolach_annotations.tsv"])
        c = self.run_dir("c", {"kolach_annotations.tsv": "gene_id\tko\tdefinition\nx\tK1\t\n"})
        with self.assertRaisesRegex(ValueError, "different columns"):
            genomes.combine_genomes(["a__b", "c"], [a, c], self.dir, ["kolach_annotations.tsv"])


    def test_combine_markers_and_metadata_in_organized_layout(self):
        from kolach.run import layout

        for name, gene in (("A", "g1"), ("B", "g2")):
            per_genome = self.dir / layout.PER_GENOME_DIR / name
            per_genome.mkdir(parents=True)
            (per_genome / "kolach_annotations.tsv").write_text(f"gene_id\taccepted_ko\n{gene}\tK10944\n")
            markers = layout.output_path(self.dir, genomes.MARKERS_TABLE, genome=name)
            markers.parent.mkdir(parents=True, exist_ok=True)
            markers.write_text(
                "gene_id\tpackage\tgate_ko\tgate_source\tplacement\tmarker\tfeature\tstatus\tunresolved_reason\n"
                f"{gene}\tamoA_pmoA\tK10944\taccepted\tRoot; pmoA\tpmoA\tK109440\trefined\t\n"
            )
            (per_genome / "kolach_specialisation_metadata.json").write_text(
                '{"genome_id": "' + name + '", "inputs": {"annotations": {"path": "x"}, "markers": {"path": "y"}}}\n'
            )
        run_dirs = [self.dir / layout.PER_GENOME_DIR / name for name in ("A", "B")]
        genomes.combine_genomes(
            ["A", "B"], run_dirs, self.dir,
            ["kolach_annotations.tsv", genomes.MARKERS_TABLE, "kolach_specialisation_metadata.json"],
            organized=True,
        )
        combined_markers = layout.output_path(self.dir, genomes.MARKERS_TABLE)
        self.assertEqual(combined_markers, self.dir / "metabolism" / "kolach_graftm_markers.tsv")
        self.assertIn("A__g1\tA\tg1\tamoA_pmoA", combined_markers.read_text())
        self.assertIn("B__g2\tB\tg2\tamoA_pmoA", combined_markers.read_text())
        import json
        meta = json.loads(layout.output_path(self.dir, "kolach_specialisation_metadata.json").read_text())
        self.assertIsNone(meta["genome_id"])
        self.assertEqual(meta["genome_column"], "genome")
        self.assertEqual(meta["inputs"]["markers"]["path"], str(combined_markers.resolve()))
        self.assertTrue(meta["inputs"]["markers"]["sha256"])

    def test_layout_per_genome_and_colliding_genome_names(self):
        from kolach.run import layout

        per_genome = self.dir / layout.PER_GENOME_DIR / "annotations"
        self.assertEqual(layout.read_path(per_genome, "kolach_annotations.tsv"), per_genome / "kolach_annotations.tsv")
        self.assertEqual(layout.read_path(per_genome, "kolach_specialisation_metadata.json"),
                         per_genome / "kolach_specialisation_metadata.json")
        self.assertEqual(layout.read_path(per_genome, "kolach_graftm_markers.tsv"),
                         self.dir / "tools" / "graftm" / "annotations.tsv")
        self.assertEqual(layout.annotation_directory(per_genome / "kolach_annotations.tsv"), per_genome)
        self.assertEqual(layout.annotation_directory(self.dir / "annotations" / "kolach_annotations.tsv"), self.dir)


if __name__ == "__main__":
    unittest.main()
