"""Gene positions for the circular genome plot (report/genome_layout.py) and `kolach plot-genome`; no network."""
import contextlib
import io
import json
from pathlib import Path
import tempfile
import unittest

from kolach import cli
from kolach.report import genome_layout as report_genome
from kolach.report import viewer as report
from kolach.run.layout import output_path
from kolach.run.manifest import RUN_MANIFEST, file_record
from tests.test_report import read_payload

ANNOTATION_HEADER = ["gene_id", "accepted_ko", "alternative_kos", "definition", "consensus_level", "evidence"]

# Prodigal's own GFF: contig lengths in "# Sequence Data:", gene IDs as <seqnum>_<n>.
PRODIGAL_GFF = """##gff-version  3
# Sequence Data: seqnum=1;seqlen=12000;seqhdr="ctgA some description"
# Model Data: version=Prodigal.v2.6.3
ctgA\tProdigal_v2.6.3\tCDS\t100\t1000\t50.0\t+\t0\tID=1_1;partial=00;
ctgA\tProdigal_v2.6.3\tCDS\t2000\t2900\t50.0\t-\t0\tID=1_2;partial=00;
# Sequence Data: seqnum=2;seqlen=5000;seqhdr="ctgB"
ctgB\tProdigal_v2.6.3\tCDS\t10\t900\t50.0\t+\t0\tID=2_1;partial=00;
ctgB\tProdigal_v2.6.3\tgene\t10\t900\t.\t+\t.\tID=ignored
"""
# Another caller's GFF (DRAM-style): ID is the protein name; lengths from ##sequence-region.
OTHER_GFF = """##gff-version 3
##sequence-region ctgC 1 8000
ctgC\tcaller\tCDS\t1\t600\t.\t+\t0\tID=geneC1;product=x
ctgC\tcaller\tCDS\t700\t1600\t.\t-\t0\tID=geneC2
##FASTA
>ctgC
ACGT
"""


def write_tsv(path, header, rows):
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text("\n".join("\t".join(map(str, row)) for row in [header, *rows]) + "\n")


class TestGenomeLayout(unittest.TestCase):
    def setUp(self):
        self.tmp = tempfile.TemporaryDirectory()
        self.dir = Path(self.tmp.name)

    def tearDown(self):
        self.tmp.cleanup()

    def test_read_gff_formats(self):
        (self.dir / "p.gff").write_text(PRODIGAL_GFF)
        lengths, genes = report_genome.read_gff(self.dir / "p.gff")
        self.assertEqual(lengths, {"ctgA": 12000, "ctgB": 5000})
        # Only CDS rows; Prodigal's native IDs also give the <contig>_<n> protein names.
        self.assertEqual(genes[1], ("ctgA", 2000, 2900, -1, ["ctgA_2", "1_2"]))
        self.assertEqual(len(genes), 3)
        (self.dir / "o.gff").write_text(OTHER_GFF)
        lengths, genes = report_genome.read_gff(self.dir / "o.gff")
        self.assertEqual((lengths, genes[0]), ({"ctgC": 8000}, ("ctgC", 1, 600, 1, ["geneC1"])))
        self.assertEqual(len(genes), 2)

    def test_layout_from_run_gff_and_fasta(self):
        gff = output_path(self.dir, report_genome.PRODIGAL_GFF)
        gff.parent.mkdir(parents=True, exist_ok=True)
        gff.write_text(PRODIGAL_GFF)
        genome_of = {"ctgA_1": "mag", "ctgA_2": "mag", "ctgB_1": "mag", "missing_1": "mag"}
        layout = report_genome.genome_layout(self.dir, genome_of, ["mag"], {"ctgA_2"})["mag"]
        # Longest contig first; lengths from the GFF headers; only wanted genes get positions.
        self.assertEqual(layout["contigs"], [["ctgA", 12000, 2], ["ctgB", 5000, 1]])
        self.assertEqual(layout["genes"], {"ctgA_2": [0, 2000, 2900, -1]})
        self.assertEqual(layout["unplaced"], 1)
        self.assertEqual(sum(map(sum, layout["dens"])), 3)
        self.assertIsNone(layout["gc"])
        # Contig FASTA: exact lengths (also of a contig without genes) and GC windows.
        fasta = self.dir / "contigs.fna"
        fasta.write_text(">ctgA\n" + "GC" * 6000 + "\n>ctgB x\n" + "AT" * 2500 + "\n>ctgE\n" + "ACGT" * 100 + "\n")
        layout = report_genome.genome_layout(self.dir, genome_of, ["mag"], set(), contigs=[fasta])["mag"]
        self.assertEqual([c[:2] for c in layout["contigs"]], [["ctgA", 12000], ["ctgB", 5000], ["ctgE", 400]])
        self.assertEqual((layout["gc"][0][0], layout["gc"][1][0]), (1.0, 0.0))
        self.assertAlmostEqual(layout["gc_mean"], (12000 + 200) / 17400, places=4)

    def test_multi_genome_prefixes(self):
        gff = output_path(self.dir, report_genome.PRODIGAL_GFF, genome="bin1")
        gff.parent.mkdir(parents=True, exist_ok=True)
        gff.write_text(PRODIGAL_GFF)
        genome_of = {"bin1__ctgA_1": "bin1", "bin1__ctgB_1": "bin1", "bin2__x": "bin2"}
        layout = report_genome.genome_layout(self.dir, genome_of, ["bin1", "bin2"], set(genome_of))
        # bin2 has no positions and is left out.
        self.assertEqual(list(layout), ["bin1"])
        self.assertEqual(layout["bin1"]["genes"]["bin1__ctgB_1"], [1, 10, 900, 1])
        remapped = dict.fromkeys(genome_of, "renamed")
        renamed = report_genome.genome_layout(self.dir, remapped, ["renamed"], set(genome_of))
        self.assertEqual(renamed["renamed"]["genes"], layout["bin1"]["genes"])
        # An explicit GFF without the prefix is matched to the combined IDs too.
        (self.dir / "o.gff").write_text(OTHER_GFF)
        genome_of = {"bin2__geneC1": "bin2", "bin2__geneC2": "bin2"}
        layout = report_genome.genome_layout(self.dir, genome_of, ["bin2"], {"bin2__geneC2"}, gffs=[self.dir / "o.gff"])
        self.assertEqual(layout["bin2"]["genes"], {"bin2__geneC2": [0, 700, 1600, -1]})

    def test_multi_genome_named_genes_is_not_dropped(self):
        for name in ("genes", "other"):
            gff = output_path(self.dir, report_genome.PRODIGAL_GFF, genome=name)
            gff.parent.mkdir(parents=True, exist_ok=True)
            gff.write_text(PRODIGAL_GFF)
        genome_of = {"genes__ctgA_1": "genes", "other__ctgA_1": "other"}
        layout = report_genome.genome_layout(self.dir, genome_of, ["genes", "other"], set(genome_of),
                                             source_names={"genes", "other"})
        self.assertEqual(set(layout), {"genes", "other"})
        self.assertIn("genes__ctgA_1", layout["genes"]["genes"])
        layout_no_manifest = report_genome.genome_layout(self.dir, genome_of, ["genes", "other"], set(genome_of))
        self.assertEqual(set(layout_no_manifest), {"genes", "other"})

    def test_separate_fastas_with_shared_contig_names(self):
        for name, end in (("A", 900), ("B", 9000)):
            gff = output_path(self.dir, report_genome.PRODIGAL_GFF, genome=name)
            gff.parent.mkdir(parents=True, exist_ok=True)
            gff.write_text(
                f"k141_1\tProdigal\tCDS\t100\t{end}\t.\t+\t0\tID=1_1;\n")
        genome_of = {"A__k141_1_1": "A", "B__k141_1_1": "B"}
        a, b = self.dir / "A.fna", self.dir / "B.fna"
        a.write_text(">k141_1\n" + "N" * 300 + "GC" * 300 + "\n")
        b.write_text(">k141_1\n" + "AT" * 5000 + "\n")
        for fastas in ([a, b], [b, a]):
            with self.subTest(fastas=fastas):
                layout = report_genome.genome_layout(self.dir, genome_of, ["A", "B"], set(genome_of), contigs=fastas)
                self.assertEqual(layout["A"]["contigs"], [["k141_1", 900, 1]])
                self.assertEqual(layout["B"]["contigs"], [["k141_1", 10000, 1]])
                self.assertEqual((layout["A"]["gc_mean"], layout["B"]["gc_mean"]), (1.0, 0.0))
                self.assertEqual(layout["B"]["genes"], {"B__k141_1_1": [0, 100, 9000, 1]})
                self.assertEqual(layout["B"]["clipped"], 0)
        a.rename(self.dir / "unlabelled.fna")
        with self.assertRaisesRegex(ValueError, "Ambiguous genome.*k141_1"):
            report_genome.genome_layout(self.dir, genome_of, ["B"], set(genome_of),
                                        contigs=[self.dir / "unlabelled.fna", b])

    def test_explicit_gff_ownership_is_independent_of_order_and_selection(self):
        genomes = self.dir / "genomes"
        for name, end in (("A", 900), ("B", 9000)):
            (genomes / name).mkdir(parents=True)
            gff = f"k141_1\tProdigal\tCDS\t100\t{end}\t.\t+\t0\tID=1_1;\n"
            (genomes / name / report_genome.PRODIGAL_GFF).write_text(gff)
            (self.dir / f"{name}.gff").write_text(gff)
        genome_of = {"A__k141_1_1": "A", "B__k141_1_1": "B"}
        gffs = [genomes / name / report_genome.PRODIGAL_GFF for name in ("A", "B")]
        layout = report_genome.genome_layout(self.dir, genome_of, ["B"], set(genome_of), gffs=gffs)
        self.assertEqual(list(layout), ["B"])
        self.assertEqual(layout["B"]["genes"], {"B__k141_1_1": [0, 100, 9000, 1]})
        layout = report_genome.genome_layout(self.dir, genome_of, ["A", "B"], set(genome_of),
                                             gffs=[self.dir / "B.gff", self.dir / "A.gff"])
        self.assertEqual(layout["A"]["genes"], {"A__k141_1_1": [0, 100, 900, 1]})
        self.assertEqual(layout["B"]["genes"], {"B__k141_1_1": [0, 100, 9000, 1]})
        (self.dir / "A.gff").rename(self.dir / "unlabelled.gff")
        with self.assertRaisesRegex(ValueError, "Ambiguous genome"):
            report_genome.genome_layout(self.dir, genome_of, ["B"], set(genome_of),
                                        gffs=[self.dir / "unlabelled.gff"])

    def test_pooled_fasta_with_distinct_contigs(self):
        genome_of = {"a1": "A", "b1": "B"}
        gff = self.dir / "pooled.gff"
        gff.write_text("a\tcaller\tCDS\t100\t250\t.\t+\t0\tID=a1\n"
                       "b\tcaller\tCDS\t100\t900\t.\t+\t0\tID=b1\n")
        fasta = self.dir / "all.fna"
        fasta.write_text(">a\n" + "N" * 300 + "GC" * 100 + "\n>b\n" + "A" * 500 + "\n>orphan\nA\n")
        layout = report_genome.genome_layout(self.dir, genome_of, ["A", "B"], set(genome_of),
                                             gffs=[gff], contigs=[fasta])
        self.assertEqual(layout["A"]["contigs"], [["a", 500, 1]])
        self.assertEqual((layout["A"]["gc_mean"], layout["B"]["gc_mean"]), (1.0, 0.0))
        self.assertEqual((layout["B"]["genes"]["b1"], layout["B"]["clipped"]), ([0, 100, 500, 1], 1))
        fasta.rename(self.dir / "A.fna")
        with self.assertRaisesRegex(ValueError, "names genome 'A'"):
            report_genome.genome_layout(self.dir, genome_of, ["A", "B"], set(genome_of),
                                        gffs=[gff], contigs=[self.dir / "A.fna"])

    def test_generic_gff_keeps_literal_ids_and_contigs_without_cds(self):
        gff = self.dir / "generic.gff"
        gff.write_text("##sequence-region empty 1 3000\n"
                       "2\tOtherCaller\tCDS\t100\t400\t.\t+\t0\tID=1_1\n"
                       "1\tOtherCaller\tCDS\t2000\t2600\t.\t+\t0\tID=2_1\n")
        genome_of = {"1_1": "g", "2_1": "g"}
        layout = report_genome.genome_layout(self.dir, genome_of, ["g"], set(genome_of), gffs=[gff])["g"]
        self.assertEqual(layout["contigs"], [["empty", 3000, 0], ["1", 2600, 1], ["2", 400, 1]])
        self.assertEqual(layout["genes"], {"2_1": [1, 2000, 2600, 1], "1_1": [2, 100, 400, 1]})

    def test_prodigal_native_ids_follow_the_contig(self):
        # Contig "2" comes first, so its native IDs are 1_<n>: the <contig>_<n> name must win.
        gff = output_path(self.dir, report_genome.PRODIGAL_GFF)
        gff.parent.mkdir(parents=True, exist_ok=True)
        gff.write_text(
            "2\tProdigal\tCDS\t100\t400\t.\t+\t0\tID=1_1;\n1\tProdigal\tCDS\t2000\t2600\t.\t+\t0\tID=2_1;\n")
        genome_of = {"1_1": "g", "2_1": "g"}
        layout = report_genome.genome_layout(self.dir, genome_of, ["g"], set(genome_of))["g"]
        names = [c[0] for c in layout["contigs"]]
        self.assertEqual(names[layout["genes"]["2_1"][0]], "2")
        self.assertEqual(names[layout["genes"]["1_1"][0]], "1")
        # The first raw ID still cannot steal the only annotated gene from contig 1.
        subset = report_genome.genome_layout(self.dir, {"1_1": "g"}, ["g"], {"1_1"})["g"]
        self.assertEqual(subset["genes"]["1_1"], [0, 2000, 2600, 1])
        self.assertEqual(subset["contigs"], [["1", 2600, 1]])


class TestPlotGenomeCli(unittest.TestCase):
    def setUp(self):
        self.tmp = tempfile.TemporaryDirectory()
        self.dir = Path(self.tmp.name)
        self.run = self.dir / "run"
        self.run.mkdir()
        # K00362/K00363: nitrate reduction (nirBD); K01601: rbcL.
        write_tsv(output_path(self.run, "kolach_annotations.tsv"), ANNOTATION_HEADER,
                  [["ctgA_1", "K00362", "-", "-", "unanimous", "kofam"],
                   ["ctgA_2", "K00363", "-", "-", "unanimous", "kofam"],
                   ["ctgB_1", "K01601", "-", "-", "unanimous", "kofam"]])

    def tearDown(self):
        self.tmp.cleanup()

    def test_plot_genome_subcommand(self):
        with contextlib.redirect_stderr(io.StringIO()) as stderr, self.assertRaises(SystemExit) as raised:
            cli.main(["plot-genome", "-a", str(self.run), "-i", "mag"])
        self.assertEqual(raised.exception.code, 1)
        self.assertIn("no gene positions", stderr.getvalue())
        gff = self.dir / "genes.gff"
        gff.write_text(PRODIGAL_GFF)
        with contextlib.redirect_stdout(io.StringIO()) as stdout:
            cli.main(["plot-genome", "-a", str(self.run), "-i", "mag", "-F", str(gff)])
        self.assertIn("Wrote genome plot", stdout.getvalue())
        data = read_payload(self.run / "visualizations" / report.GENOME_PLOT_FILE)
        self.assertEqual(data["meta"]["mode"], "plot")
        self.assertEqual((data["maps"], data["modules"]), ([], {}))
        self.assertEqual(set(data["layout"]["mag"]["genes"]), {"ctgA_1", "ctgA_2", "ctgB_1"})
        # Categories for the plot travel with the EMERGE pathways.
        self.assertEqual(data["pathways"]["cat_of"]["nitrogen_redox"], "Nitrogen cycling")
        self.assertLessEqual(len(data["pathways"]["categories"]), 8)
        with contextlib.redirect_stderr(io.StringIO()), self.assertRaises(SystemExit):
            cli.main(["plot-genome", "-a", str(self.run), "-F", str(self.dir / "absent.gff")])
        # The pathway report itself carries no positions.
        self.assertEqual(report.collect_report_data(self.run, None, genome_id="mag")["layout"], {})

    def test_plot_reuses_report_only_run_mapping(self):
        # The pooled output directory can share its name with one mapped genome.
        run = self.dir / "a"
        self.run.rename(run)
        gff = output_path(run, report_genome.PRODIGAL_GFF)
        gff.parent.mkdir(parents=True, exist_ok=True)
        gff.write_text(PRODIGAL_GFF)
        mapping = self.dir / "genome-map.tsv"
        write_tsv(mapping, ["gene_id", "genome"], [["ctgA_1", "a"], ["ctgA_2", "a"], ["ctgB_1", "b"]])
        (run / RUN_MANIFEST).write_text(json.dumps({
            "inputs": [{"genome": "pooled"}], "settings": {"add_specialisations": False, "add_report": True},
            "gene_genome_map": file_record(mapping),
        }))
        data = read_payload(report.build_genome_plot(run, genomes=["b"]))
        self.assertEqual(data["genomes"], ["b"])
        self.assertEqual(data["layout"]["b"]["contigs"], [["ctgB", 5000, 1]])
        self.assertEqual(set(data["layout"]["b"]["genes"]), {"ctgB_1"})

    def test_protein_run_ignores_stale_default_gff(self):
        gff = output_path(self.run, report_genome.PRODIGAL_GFF)
        gff.parent.mkdir(parents=True, exist_ok=True)
        gff.write_text(PRODIGAL_GFF)
        (self.run / RUN_MANIFEST).write_text(json.dumps({
            "inputs": [{"genome": "mag"}], "input_type": "protein", "settings": {"add_specialisations": False},
        }))
        with self.assertRaisesRegex(ValueError, "no gene positions: pass"):
            report.build_genome_plot(self.run)
        data = read_payload(report.build_genome_plot(self.run, gffs=[gff]))
        self.assertEqual(set(data["layout"]["mag"]["genes"]), {"ctgA_1", "ctgA_2", "ctgB_1"})

    def test_every_emerge_group_has_a_category(self):
        from kolach.metabolism.evaluate import load_rules
        groups = {rule.pathway_id.split("-")[0] for rule in load_rules()}
        listed = {group for groups_ in report.EMERGE_CATEGORIES.values() for group in groups_}
        self.assertEqual(groups - listed, set())

    def test_genome_plot_embeds_optional_metadata(self):
        gff = self.dir / "genes.gff"
        gff.write_text(PRODIGAL_GFF)
        meta = self.dir / "meta.tsv"
        meta.write_text("genome\tcompleteness\tgroup\nmag\t99.1\tsoil\n")
        out = report.build_genome_plot(self.run, genome_id="mag", gffs=[gff], metadata=meta)
        data = read_payload(out)
        self.assertEqual(data["meta"]["mode"], "plot")
        self.assertIsNone(data["diagnostics"])
        self.assertIsNone(data["compare"])
        self.assertEqual(data["metadata"]["columns"], ["completeness", "group"])
        self.assertEqual(data["metadata"]["genomes"]["mag"], {"completeness": "99.1", "group": "soil"})


if __name__ == "__main__":
    unittest.main()
