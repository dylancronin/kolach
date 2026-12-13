"""Unit tests for kolach.analysis.export."""

import csv
import gzip
from pathlib import Path
import tempfile
import unittest

from kolach.analysis.export import EXPORT_FORMATS, _format_gbk_qualifier, _gff3_escape, export_annotations


def _write_single_run(root: Path) -> tuple[Path, Path, Path, Path]:
    """Create a realistic single-genome kolach output directory with genes/ and contigs."""
    ann_dir = root / "annotations"
    genes_dir = root / "genes"
    ann_dir.mkdir(parents=True)
    genes_dir.mkdir(parents=True)

    ann_tsv = ann_dir / "kolach_annotations.tsv"
    ann_tsv.write_text(
        "gene_id\taccepted_ko\talternative_kos\tdefinition\talternative_definition\t"
        "consensus_level\tkofam_evalue\teggnog_evalue\tdbcan_id\tdbcan_sub_substrate\n"
        "contig1_1\tK00001\tK00002\talcohol dehydrogenase; Zn-dependent [EC:1.1.1.1], 50% id & high=true\talt def\t"
        "unanimous\t1e-50\t2e-45\tGH13,CBM48\tstarch\n"
        "contig1_2\tK00003\t-\thomoserine \"dehydrogenase\"\t-\t"
        "single_tool\t-\t-\t-\t-\n"
        "contig1_3\t-\tK00004,K00005\t-\talt_conflict\t"
        "conflict\t-\t-\tGH5\t-\n"
        "contig1_4\t-\t-\t-\t-\t"
        "unannotated\t-\t-\t-\t-\n",
        encoding="utf-8",
    )

    faa = genes_dir / "proteins.faa"
    faa.write_text(
        ">contig1_1 # 10 # 100 # 1 # ID=1_1\n"
        "MKTAYIAKQRQISFVKSHFSRQLEERLGLIEVQAPILSRVGDGTQDNLSGAEKAVQVKVKALPDAQFEVVHSLAKWKRQQIAAALE*\n"
        ">contig1_2 # 120 # 210 # -1 # ID=1_2\n"
        "MAAAAATTTTT\n"
        ">contig1_3 # 220 # 310 # 1 # ID=1_3\n"
        "MGGGGGG\n"
        ">contig1_4 # 320 # 400 # 1 # ID=1_4\n"
        "MCCCCCC\n",
        encoding="utf-8",
    )

    gff = genes_dir / "genes.gff"
    gff.write_text(
        "##gff-version 3\n"
        "# Sequence Data: seqnum=1;seqlen=450;seqhdr=\"contig1\"\n"
        "contig1\tProdigal_v2.6.3\tCDS\t10\t100\t50.0\t+\t0\tID=1_1;partial=00;product=old_product\n"
        "contig1\tProdigal_v2.6.3\tCDS\t120\t210\t40.0\t-\t1\tID=1_2;partial=00\n"
        "contig1\tProdigal_v2.6.3\tCDS\t220\t310\t30.0\t+\t2\tID=1_3;partial=00\n"
        "contig1\tProdigal_v2.6.3\tCDS\t320\t400\t20.0\t+\t0\tID=1_4;partial=00\n",
        encoding="utf-8",
    )

    contigs = root / "sample_genome.fna"
    contigs.write_text(
        ">contig1 description\n" + ("ATGCGTACGA" * 45) + "\n",
        encoding="utf-8",
    )
    return ann_tsv, faa, gff, contigs


def _write_anvio_map(path: Path, genes: list[str]) -> Path:
    path.write_text("gene_id\tgene_callers_id\n" + "".join(
        f"{gene}\t{i}\n" for i, gene in enumerate(genes, start=1)
    ))
    return path


class TestExportSingleGenome(unittest.TestCase):
    def test_protein_run_ignores_previous_predictions_and_allows_overrides(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp) / "run"
            _, faa, gff, _ = _write_single_run(root)
            (root / "kolach_run.json").write_text('{"input_type": "protein"}')
            for fmt, kwargs in (("fasta", {"protein_fasta": [faa]}), ("gff3", {"gff": [gff]})):
                out = root / fmt
                with self.assertRaisesRegex(FileNotFoundError, "protein-input"):
                    export_annotations(out, annotation_dir=root, formats=[fmt])
                result = export_annotations(out, annotation_dir=root, formats=[fmt], **kwargs)
                self.assertTrue(result[fmt][0].is_file())

    def test_kegg_mapper_default_and_alternatives(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp) / "run"
            out1 = Path(tmp) / "out_default"
            out2 = Path(tmp) / "out_alts"
            _write_single_run(root)

            res1 = export_annotations(out1, annotation_dir=root, formats=["kegg-mapper"])
            self.assertEqual(len(res1["kegg-mapper"]), 1)
            lines1 = res1["kegg-mapper"][0].read_text(encoding="utf-8").splitlines()
            # No header; only accepted KOs
            self.assertEqual(lines1, ["contig1_1\tK00001", "contig1_2\tK00003"])

            res2 = export_annotations(
                out2, annotation_dir=root, formats=["kegg-mapper"], include_alternatives=True
            )
            lines2 = res2["kegg-mapper"][0].read_text(encoding="utf-8").splitlines()
            self.assertEqual(
                lines2,
                [
                    "contig1_1\tK00001",
                    "contig1_1\tK00002",
                    "contig1_2\tK00003",
                    "contig1_3\tK00004",
                    "contig1_3\tK00005",
                ],
            )

    def test_anvio_functions_txt_schema_and_values(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp) / "run"
            out = Path(tmp) / "out"
            _write_single_run(root)

            with self.assertRaisesRegex(ValueError, "integer gene_callers_id"):
                export_annotations(out, annotation_dir=root, formats=["anvio"])
            self.assertEqual(list(out.iterdir()), [])
            mapping = _write_anvio_map(root / "anvio.tsv", [f"contig1_{i}" for i in range(1, 5)])
            res = export_annotations(out, annotation_dir=root, formats=["anvio"], anvio_gene_map=mapping)
            path = res["anvio"][0]
            with open(path, encoding="utf-8", newline="") as handle:
                reader = csv.DictReader(handle, delimiter="\t")
                self.assertEqual(
                    reader.fieldnames,
                    ["gene_callers_id", "source", "accession", "function", "e_value"],
                )
                rows = list(reader)

            # Every e_value must parse as float (anvi-import-functions requirement)
            for r in rows:
                float(r["e_value"])
                self.assertNotEqual(r["function"], "-")

            by_key = {(r["gene_callers_id"], r["source"], r["accession"]): r for r in rows}
            # Best e-value between kofam (1e-50) and eggnog (2e-45) is 1e-50
            self.assertEqual(float(by_key[("1", "kolach_KO", "K00001")]["e_value"]), 1e-50)
            # DeepKOALA/no-evalue call falls back to 0.0
            self.assertEqual(by_key[("2", "kolach_KO", "K00003")]["e_value"], "0.0")
            # dbCAN rows emitted for GH13, CBM48, and GH5
            self.assertEqual(by_key[("1", "kolach_dbCAN", "GH13")]["function"], "GH13 (starch)")
            self.assertEqual(by_key[("1", "kolach_dbCAN", "CBM48")]["function"], "CBM48 (starch)")
            self.assertEqual(by_key[("3", "kolach_dbCAN", "GH5")]["function"], "GH5")
            # Unannotated gene omitted
            self.assertFalse(any(r["gene_callers_id"] == "4" for r in rows))

            mapping.write_text("gene_id\tgene_callers_id\ncontig1_1\t1\ncontig1_2\t01\n")
            with self.assertRaisesRegex(ValueError, "share anvi'o gene_callers_id"):
                export_annotations(out, annotation_dir=root, formats=["anvio"], anvio_gene_map=mapping)

    def test_export_output_cannot_alias_input(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp) / "run"
            _, fasta, _, _ = _write_single_run(root)
            original = fasta.read_bytes()
            out = Path(tmp) / "out"
            out.mkdir()
            destination = out / "kolach_proteins.faa"
            for alias in (destination.hardlink_to, destination.symlink_to):
                alias(fasta)
                with self.assertRaisesRegex(ValueError, "overwrite an input file"):
                    export_annotations(out, annotation_dir=root, formats=["kegg-mapper", "fasta"])
                self.assertEqual(list(out.iterdir()), [destination])
                self.assertEqual(fasta.read_bytes(), original)
                destination.unlink()
            fasta.rename(destination)
            with self.assertRaisesRegex(ValueError, "overwrite an input file"):
                export_annotations(out, annotation_dir=root, formats=["fasta"], protein_fasta=destination)
            self.assertEqual(destination.read_bytes(), original)

    def test_genbank_preserves_genetic_code_and_checks_all_cds_contigs(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp) / "run"
            _, _, gff, contigs = _write_single_run(root)
            out = Path(tmp) / "out"
            version, sequence, features = gff.read_text().split("\n", 2)
            gff.write_text(f"{version}\n{sequence}\n# Model Data: version=Prodigal.v2.6.3;transl_table=4;uses_sd=1\n"
                           + features.replace("ID=1_2;", "ID=1_2;transl_table=25;"))
            written = export_annotations(out, annotation_dir=root, formats=["genbank"], contigs=contigs)
            gbk = written["genbank"][0]
            original = gbk.read_text()
            self.assertEqual([line.strip() for line in original.splitlines() if "/transl_table" in line],
                             ["/transl_table=4", "/transl_table=25", "/transl_table=4", "/transl_table=4"])
            with gff.open("a") as handle:
                handle.write("unmatched\tProdigal\tCDS\t1\t9\t.\t+\t0\tID=2_1\n")
            with self.assertRaisesRegex(ValueError, "missing from the contig FASTA: unmatched"):
                export_annotations(out, annotation_dir=root, formats=["genbank"], contigs=contigs)
            self.assertEqual(gbk.read_text(), original)

    def test_fasta_auto_discovery_and_headers(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp) / "run"
            out = Path(tmp) / "out"
            _write_single_run(root)

            res = export_annotations(out, annotation_dir=root, formats=["fasta"])
            text = res["fasta"][0].read_text(encoding="utf-8")
            headers = [line for line in text.splitlines() if line.startswith(">")]
            self.assertEqual(len(headers), 4)
            self.assertIn("[KO=K00001]", headers[0])
            self.assertIn("alcohol dehydrogenase", headers[0])
            self.assertIn("[dbCAN=GH13,CBM48]", headers[0])
            self.assertIn("[KO=K00003]", headers[1])
            self.assertIn("[dbCAN=GH5]", headers[2])
            self.assertNotIn("[KO=", headers[3])
            self.assertNotIn("[dbCAN=", headers[3])

    def test_gff3_escaping_and_column_compliance(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp) / "run"
            out = Path(tmp) / "out"
            _write_single_run(root)

            res = export_annotations(out, annotation_dir=root, formats=["gff3"])
            lines = res["gff3"][0].read_text(encoding="utf-8").splitlines()
            self.assertEqual(lines[0], "##gff-version 3")

            cds_lines = [line for line in lines if not line.startswith("#") and line.strip()]
            self.assertEqual(len(cds_lines), 4)
            for line in cds_lines:
                cols = line.split("\t")
                self.assertEqual(len(cols), 9)

            # Check percent-encoding on contig1_1 product and dbcan
            attrs1 = dict(item.split("=", 1) for item in cds_lines[0].split("\t")[8].split(";"))
            self.assertEqual(attrs1["ko"], "K00001")
            self.assertEqual(attrs1["consensus_level"], "unanimous")
            self.assertEqual(attrs1["dbcan"], "GH13,CBM48")
            # Old product= was replaced, not duplicated; special chars percent-encoded
            self.assertNotIn("old_product", cds_lines[0])
            self.assertIn("%3B", attrs1["product"])  # ;
            self.assertIn("%2C", attrs1["product"])  # ,
            self.assertIn("%25", attrs1["product"])  # %
            self.assertIn("%26", attrs1["product"])  # &
            self.assertIn("%3D", attrs1["product"])  # =

            # Unannotated gene has consensus_level=unannotated, no ko/product/dbcan
            attrs4 = dict(item.split("=", 1) for item in cds_lines[3].split("\t")[8].split(";"))
            self.assertEqual(attrs4["consensus_level"], "unannotated")
            self.assertNotIn("ko", attrs4)
            self.assertNotIn("product", attrs4)
            self.assertNotIn("dbcan", attrs4)

    def test_gff3_adds_version_header_and_preserves_fasta_section(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp) / "run"
            out = Path(tmp) / "out"
            ann_tsv, _, _, _ = _write_single_run(root)
            gz_gff = Path(tmp) / "custom.gff.gz"
            with gzip.open(gz_gff, "wt", encoding="utf-8") as handle:
                handle.write(
                    "contig1\tProdigal\tCDS\t10\t100\t.\t+\t0\tID=1_1\n"
                    "##FASTA\n"
                    ">contig1\n"
                    "ATGC\n"
                )
            res = export_annotations(out, annotation_table=ann_tsv, formats=["gff3"], gff=gz_gff)
            lines = res["gff3"][0].read_text(encoding="utf-8").splitlines()
            self.assertEqual(lines[0], "##gff-version 3")
            self.assertIn("##FASTA", lines)
            self.assertEqual(lines[-2:], [">contig1", "ATGC"])

    def test_genbank_format_compliance(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp) / "run"
            out = Path(tmp) / "out"
            _, _, _, contigs = _write_single_run(root)

            res = export_annotations(out, annotation_dir=root, formats=["genbank"], contigs=contigs)
            self.assertEqual(len(res["genbank"]), 1)
            text = res["genbank"][0].read_text(encoding="utf-8")
            lines = text.splitlines()

            self.assertTrue(lines[0].startswith("LOCUS       contig1"))
            self.assertIn("450 bp    DNA     linear   BCT", lines[0])
            self.assertIn("FEATURES             Location/Qualifiers", lines)
            self.assertIn("     source          1..450", lines)
            self.assertIn("     CDS             10..100", lines)
            self.assertIn("     CDS             complement(120..210)", lines)
            self.assertIn('                     /db_xref="KEGG:K00001"', lines)
            self.assertIn('                     /db_xref="CAZy:GH13"', lines)
            self.assertIn('                     /db_xref="CAZy:CBM48"', lines)
            self.assertIn("                     /codon_start=1", lines)
            self.assertIn("                     /codon_start=2", lines)
            self.assertIn("                     /codon_start=3", lines)
            self.assertIn("                     /transl_table=11", lines)
            # Quotes inside product are doubled per GenBank spec
            self.assertTrue(any('homoserine ""dehydrogenase""' in ln for ln in lines))
            # Unannotated gene gets hypothetical protein
            self.assertIn('                     /product="hypothetical protein"', lines)
            # All qualifier lines wrapped to <= 79 chars
            origin_idx = lines.index("ORIGIN")
            for ln in lines[:origin_idx]:
                if ln.startswith("                     /"):
                    self.assertLessEqual(len(ln), 79, f"Qualifier line too long: {ln}")
            # Translation has no trailing '*'
            self.assertFalse(any("*" in ln for ln in lines[:origin_idx] if "translation" in ln or ln.startswith("                     ")))

            # ORIGIN formatting: 60 bp per line in 6x10 groups
            origin_lines = lines[origin_idx + 1:-1]
            self.assertEqual(lines[-1], "//")
            self.assertEqual(len(origin_lines), 8)  # 450 = 7*60 + 30
            self.assertTrue(origin_lines[0].startswith("        1 "))
            self.assertTrue(origin_lines[1].startswith("       61 "))
            self.assertTrue(origin_lines[-1].startswith("      421 "))
            reconstructed = "".join("".join(ln[10:].split()) for ln in origin_lines)
            self.assertEqual(reconstructed, ("ATGCGTACGA" * 45).lower())

    def test_all_formats_and_error_cases(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp) / "run"
            out = Path(tmp) / "out"
            _, _, _, contigs = _write_single_run(root)

            mapping = _write_anvio_map(root / "anvio.tsv", [f"contig1_{i}" for i in range(1, 5)])
            res = export_annotations(out, annotation_dir=root, formats=EXPORT_FORMATS, contigs=contigs,
                                     anvio_gene_map=mapping)
            self.assertEqual(set(res.keys()), set(EXPORT_FORMATS))
            for paths in res.values():
                self.assertTrue(all(p.is_file() for p in paths))

            with self.assertRaises(ValueError):
                export_annotations(out, formats=["kegg-mapper"])
            with self.assertRaises(ValueError):
                export_annotations(out, annotation_dir=root, formats=["unknown"])
            with self.assertRaises(ValueError):
                export_annotations(out, annotation_dir=root, formats=["genbank"])

    def test_gff3_escape_helper(self):
        self.assertEqual(_gff3_escape("a%b;c=d&e,f\tg"), "a%25b%3Bc%3Dd%26e%2Cf%09g")


class TestExportMultiGenome(unittest.TestCase):
    def test_multi_genome_export_all_formats(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp) / "multi_run"
            (root / "annotations").mkdir(parents=True)
            (root / "genes").mkdir(parents=True)

            (root / "annotations" / "kolach_annotations.tsv").write_text(
                "gene_id\tgenome\tsource_gene_id\taccepted_ko\talternative_kos\tdefinition\t"
                "consensus_level\tkofam_evalue\tdbcan_id\n"
                "magA__c1_1\tmagA\tc1_1\tK00001\t-\tenzyme A\tunanimous\t1e-30\tGH13\n"
                "magB__c1_1\tmagB\tc1_1\tK00002\t-\tenzyme B\tmajority\t1e-20\t-\n",
                encoding="utf-8",
            )
            (root / "genes" / "magA.faa").write_text(">c1_1\nMAAA\n", encoding="utf-8")
            (root / "genes" / "magB.faa").write_text(">c1_1\nMTTT\n", encoding="utf-8")
            (root / "genes" / "magA.gff").write_text(
                "##gff-version 3\nc1\tProdigal\tCDS\t1\t60\t.\t+\t0\tID=1_1\n",
                encoding="utf-8",
            )
            (root / "genes" / "magB.gff").write_text(
                "##gff-version 3\nc1\tProdigal\tCDS\t1\t60\t.\t-\t0\tID=1_1\n",
                encoding="utf-8",
            )
            c_a = Path(tmp) / "magA.fna"
            c_b = Path(tmp) / "magB.fna"
            c_a.write_text(">c1\n" + "ATG" * 20 + "\n", encoding="utf-8")
            c_b.write_text(">c1\n" + "CTA" * 20 + "\n", encoding="utf-8")

            out = Path(tmp) / "exported"
            mapping = _write_anvio_map(root / "anvio.tsv", ["magA__c1_1", "magB__c1_1"])
            res = export_annotations(
                out,
                annotation_dir=root,
                formats=EXPORT_FORMATS,
                contigs=[c_a, c_b],
                anvio_gene_map=mapping,
            )

            # Per-genome FASTA, GFF3, GenBank files
            self.assertEqual([p.name for p in res["fasta"]], ["magA.faa", "magB.faa"])
            self.assertEqual([p.name for p in res["gff3"]], ["magA.gff3", "magB.gff3"])
            self.assertEqual([p.name for p in res["genbank"]], ["magA.gbk", "magB.gbk"])

            # Verify same contig/gene IDs in magA and magB got their respective annotations!
            self.assertIn("[KO=K00001] enzyme A [dbCAN=GH13]", (out / "magA.faa").read_text())
            self.assertIn("[KO=K00002] enzyme B", (out / "magB.faa").read_text())
            self.assertIn("ko=K00001", (out / "magA.gff3").read_text())
            self.assertIn("ko=K00002", (out / "magB.gff3").read_text())
            self.assertIn('/db_xref="KEGG:K00001"', (out / "magA.gbk").read_text())
            self.assertIn("complement(1..60)", (out / "magB.gbk").read_text())
            self.assertIn('/db_xref="KEGG:K00002"', (out / "magB.gbk").read_text())

            # Genome subset filtering
            out_sub = Path(tmp) / "exported_sub"
            sub = export_annotations(
                out_sub, annotation_dir=root, formats=["kegg-mapper", "fasta"], genomes=["magB"]
            )
            self.assertEqual(sub["kegg-mapper"][0].read_text().splitlines(), ["magB__c1_1\tK00002"])
            self.assertEqual([p.name for p in sub["fasta"]], ["magB.faa"])

            with self.assertRaises(ValueError):
                export_annotations(out_sub, annotation_dir=root, formats=["kegg-mapper"], genomes=["missing"])

    def test_genbank_no_cross_genome_protein_leakage(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp) / "multi_run"
            (root / "annotations").mkdir(parents=True)
            (root / "genes").mkdir(parents=True)
            (root / "annotations" / "kolach_annotations.tsv").write_text(
                "gene_id\tgenome\tsource_gene_id\taccepted_ko\tdefinition\tconsensus_level\n"
                "magA__c1_1\tmagA\tc1_1\tK00001\tenzyme A\tunanimous\n"
                "magB__c1_1\tmagB\tc1_1\tK00002\tenzyme B\tmajority\n",
                encoding="utf-8",
            )
            (root / "genes" / "magA.faa").write_text(">c1_1\nMAAAAAAAAA\n", encoding="utf-8")
            # magB.faa intentionally lacks c1_1
            (root / "genes" / "magB.faa").write_text(">c1_99\nMTTTTTTTTT\n", encoding="utf-8")
            (root / "genes" / "magA.gff").write_text(
                "##gff-version 3\nc1\tProdigal\tCDS\t1\t60\t.\t+\t0\tID=1_1\n", encoding="utf-8",
            )
            (root / "genes" / "magB.gff").write_text(
                "##gff-version 3\nc1\tProdigal\tCDS\t1\t60\t.\t+\t0\tID=1_1\n", encoding="utf-8",
            )
            c_a = Path(tmp) / "magA.fna"
            c_b = Path(tmp) / "magB.fna"
            c_a.write_text(">c1\n" + "ATG" * 20 + "\n", encoding="utf-8")
            c_b.write_text(">c1\n" + "CTA" * 20 + "\n", encoding="utf-8")

            out = Path(tmp) / "gbk_out"
            export_annotations(out, annotation_dir=root, formats=["genbank"], contigs=[c_a, c_b])
            self.assertIn('/translation="MAAAAAAAAA"', (out / "magA.gbk").read_text())
            self.assertNotIn("MAAAAAAAAA", (out / "magB.gbk").read_text())
            self.assertNotIn("/translation=", (out / "magB.gbk").read_text())

    def test_gff3_dot_and_empty_value_attributes(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp) / "run"
            (root / "annotations").mkdir(parents=True)
            ann = root / "annotations" / "kolach_annotations.tsv"
            ann.write_text(
                "gene_id\taccepted_ko\tdefinition\tconsensus_level\n"
                "c1_1\tK00001\tenzyme\tunanimous\n",
                encoding="utf-8",
            )
            gff = Path(tmp) / "in.gff"
            gff.write_text(
                "##gff-version 3\n"
                "c1\tProdigal\tCDS\t1\t30\t.\t+\t0\tID=1_1;empty_key=\n"
                "c1\tProdigal\tCDS\t40\t60\t.\t+\t0\t.\n",
                encoding="utf-8",
            )
            out = Path(tmp) / "out"
            res = export_annotations(out, annotation_table=ann, formats=["gff3"], gff=gff)
            lines = [ln for ln in res["gff3"][0].read_text().splitlines() if not ln.startswith("#")]
            # Empty attribute value keeps '=' (never bare key)
            self.assertIn("empty_key=", lines[0].split("\t")[8])
            # Unmatched CDS with '.' stays '.' (never empty or '.;...')
            self.assertEqual(lines[1].split("\t")[8], ".")

    def test_multi_genome_missing_and_unmatched_gene_files_raise(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp) / "multi_run"
            (root / "annotations").mkdir(parents=True)
            (root / "genes").mkdir(parents=True)
            (root / "annotations" / "kolach_annotations.tsv").write_text(
                "gene_id\tgenome\tsource_gene_id\taccepted_ko\n"
                "magA__c1_1\tmagA\tc1_1\tK00001\n"
                "magB__c1_1\tmagB\tc1_1\tK00002\n",
                encoding="utf-8",
            )
            gff_a = root / "genes" / "magA.gff"
            gff_a.write_text("##gff-version 3\nc1\tProdigal\tCDS\t1\t30\t.\t+\t0\tID=1_1\n", encoding="utf-8")

            out = Path(tmp) / "out"
            # Auto-discovery must fail rather than silently dropping magB
            with self.assertRaisesRegex(FileNotFoundError, "magB"):
                export_annotations(out, annotation_dir=root, formats=["gff3"])

            # Explicit files filtered by genomes=["magB"] exports only magB
            gff_b = root / "genes" / "magB.gff"
            gff_b.write_text("##gff-version 3\nc1\tProdigal\tCDS\t1\t30\t.\t+\t0\tID=1_1\n", encoding="utf-8")
            res = export_annotations(out, annotation_dir=root, formats=["gff3"], gff=[gff_a, gff_b], genomes=["magB"])
            self.assertEqual([p.name for p in res["gff3"]], ["magB.gff3"])

            # Unmatched explicit file in multi-genome run raises ValueError
            unknown_gff = Path(tmp) / "mystery.gff"
            unknown_gff.write_text("##gff-version 3\n", encoding="utf-8")
            with self.assertRaisesRegex(ValueError, "Could not match"):
                export_annotations(out, annotation_dir=root, formats=["gff3"], gff=[unknown_gff])

    def test_genbank_rejects_out_of_bounds_cds_and_sanitizes_qualifier_newlines(self):
        lines = _format_gbk_qualifier("note", "line1\nline2\r\n\tline3")
        self.assertEqual(lines, ['                     /note="line1 line2 line3"'])
        for ln in lines:
            self.assertNotIn("\n", ln)
            self.assertNotIn("\r", ln)
            self.assertNotIn("\t", ln)

        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp) / "run"
            (root / "annotations").mkdir(parents=True)
            (root / "genes").mkdir(parents=True)
            (root / "annotations" / "kolach_annotations.tsv").write_text(
                "gene_id\taccepted_ko\n"
                "c1_1\tK00001\n",
                encoding="utf-8",
            )
            (root / "genes" / "genes.gff").write_text(
                "##gff-version 3\nc1\tProdigal\tCDS\t100\t200\t.\t+\t0\tID=1_1\n",
                encoding="utf-8",
            )
            short_contig = Path(tmp) / "short.fna"
            short_contig.write_text(">c1\nATGCATGC\n", encoding="utf-8")
            with self.assertRaisesRegex(ValueError, "out of bounds"):
                export_annotations(Path(tmp) / "out", annotation_dir=root, formats=["genbank"], contigs=short_contig)


if __name__ == "__main__":
    unittest.main()
