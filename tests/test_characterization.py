"""Characterization test suite for kolach.analysis.integrate.

Covers consensus adjudication, multi-tool agreement/conflict, candidate rescue,
eggNOG multi-KO disambiguation, FASTA ordering, score selection, definition
resolution, and table exports.
"""
import bz2
import csv
import gzip
from pathlib import Path
import tarfile
import tempfile
import unittest
import unittest.mock
import zipfile

import polars as pl

from kolach.analysis.integrate import (
    integrate_annotations,
    parse_kos,
    format_kos,
    get_single_ko_definition,
    resolve_definition_for_kos,
    load_ko_definitions,
    read_fasta_ids,
)


class TestCharacterization(unittest.TestCase):
    def setUp(self):
        self.temp_dir = tempfile.TemporaryDirectory()
        self.tmp = Path(self.temp_dir.name)

    def tearDown(self):
        self.temp_dir.cleanup()

    def _write_tsv(self, filename: str, content: str) -> Path:
        p = self.tmp / filename
        p.write_text(content.strip() + "\n", encoding="utf-8")
        return p

    def test_kofam_score_selection(self):
        # Each hit is scored on its profile's type; a domain profile never falls back to full metrics.
        kf = self._write_tsv("kf.tsv", "gene_id\tko\tassignment\tscore_type\tbit_score\te_value\t"
                                       "domain_bit_score\tdomain_e_value\tthreshold\n"
                                       "full\tK00001\tthreshold\tfull\t100.0\t1e-10\t50.0\t1e-05\t10\n"
                                       "domain\tK00001\tthreshold\tdomain\t100.0\t1e-10\t50.0\t1e-05\t10\n"
                                       "missing\tK00001\tthreshold\tdomain\t100.0\t1e-10\t-\t-\t10\n"
                                       "other\tK00001\tthreshold\tother\t100.0\t1e-10\t50.0\t1e-05\t10\n")
        rows = {row["gene_id"]: row for row in integrate_annotations(kofam_tsv=kf).summary.iter_rows(named=True)}
        selected = {gene: (row["kofam_bit_score"], row["kofam_evalue"], row["kofam_score_type"])
                    for gene, row in rows.items()}
        self.assertEqual(selected, {"full": ("100.0", "1e-10", "full"), "domain": ("50.0", "1e-05", "domain"),
                                    "missing": ("-", "-", "domain"), "other": ("-", "-", "-")})

    def test_scores_use_exact_float_rounding_at_cutoffs(self):
        # Polars/IEEE-754 exact rounding parses 0.89999999999999999 as 0.9
        # (passing) and 0.8999999999999999 as one ULP below 0.9 (below threshold),
        # while 1e-23 parses exactly at the cutoff.
        deepkoala = self._write_tsv("dk.tsv", "name\tpredict_label\tprobability\tthreshold\n"
                                    "g1\tK00001\t0.89999999999999999\t0.9\n"
                                    "g1b\tK00001\t0.8999999999999999\t0.9\n")
        kofam = self._write_tsv("kf.tsv", "gene_id\tko\tbit_score\tthreshold\tscore_type\n"
                                "g2\tK00002\t0.89999999999999999\t0.9\tfull\n"
                                "g2b\tK00002\t0.8999999999999999\t0.9\tfull\n")
        eggnog = self._write_tsv("en.tsv", "#query\tkegg_ko\tscore\tevalue\n"
                                 "g3\tK00003\t0.89999999999999999\t1e-23\n"
                                 "g3b\tK00003\t0.8999999999999999\t1e-23\n"
                                 "g4\tK00004\t1.0\t1e-23\n")
        result = integrate_annotations(kofam_tsv=kofam, deepkoala_tsv=deepkoala, eggnog_tsv=eggnog,
                                       eggnog_max_evalue=1e-23, eggnog_min_bitscore=0.9)
        by_gene = {row["gene_id"]: row for row in result.evidence.iter_rows(named=True)}
        self.assertEqual(by_gene["g1"]["original_status"], "threshold_passing")
        self.assertEqual(by_gene["g1"]["deepkoala_probability"], "0.9")
        self.assertEqual(by_gene["g1b"]["original_status"], "below_threshold")
        self.assertEqual(by_gene["g1b"]["deepkoala_probability"], "0.8999999999999999")
        self.assertEqual(by_gene["g2"]["original_status"], "threshold_passing")
        self.assertEqual(by_gene["g2"]["bit_score"], "0.9")
        self.assertEqual(by_gene["g2b"]["original_status"], "below_threshold")
        self.assertEqual(by_gene["g2b"]["bit_score"], "0.8999999999999999")
        self.assertEqual(by_gene["g3"]["original_status"], "threshold_passing")
        self.assertEqual(by_gene["g3"]["e_value"], "1e-23")
        self.assertEqual(by_gene["g3b"]["original_status"], "below_threshold")
        self.assertEqual(by_gene["g4"]["original_status"], "threshold_passing")
        self.assertEqual(by_gene["g4"]["e_value"], "1e-23")

    def test_integer_score_keeps_every_digit(self):
        eggnog = self._write_tsv("en.tsv", "#query\tkegg_ko\tscore\tevalue\n"
                                 "g1\tK00001\t9007199254740993\t0\n")
        result = integrate_annotations(eggnog_tsv=eggnog)
        self.assertEqual(result.summary["eggnog_bit_score"][0], "9007199254740993.0")
        self.assertEqual(result.evidence["bit_score"][0], "9007199254740993.0")
        labels = self._write_tsv("dk.tsv", "name\tpredict_label\ng1\tK00001\n")
        combined = integrate_annotations(eggnog_tsv=eggnog, deepkoala_tsv=labels)
        self.assertEqual(combined.summary["eggnog_bit_score"][0], "9007199254740993.0")
        eggnog_evidence = combined.evidence.filter(pl.col("method") == "eggnog")
        self.assertEqual(eggnog_evidence["bit_score"][0], "9007199254740993.0")

    def test_parse_and_format_kos(self):
        self.assertEqual(parse_kos("K00001,K00002"), {"K00001", "K00002"})
        self.assertEqual(parse_kos("K00001; K00002"), {"K00001", "K00002"})
        self.assertEqual(parse_kos("-"), set())
        self.assertEqual(parse_kos(None), set())
        self.assertEqual(format_kos({"K00002", "K00001"}), "K00001,K00002")
        self.assertEqual(format_kos(set()), "-")

    def test_definitions(self):
        ko_defs = {"K00001": "alcohol dehydrogenase", "K00002": "alcohol dehydrogenase (NADP+)"}
        self.assertEqual(get_single_ko_definition("K00001", ko_defs), "alcohol dehydrogenase")
        self.assertEqual(get_single_ko_definition("K99999", ko_defs), "-")
        self.assertEqual(
            resolve_definition_for_kos({"K00001", "K00002"}, ko_defs),
            "K00001: alcohol dehydrogenase; K00002: alcohol dehydrogenase (NADP+)",
        )

    def test_unanimous_3_tools(self):
        kf = self._write_tsv("kf.tsv", "gene_id\tko\tassignment\tbit_score\te_value\tthreshold\tscore_type\ng1\tK00001\tthreshold\t150.0\t1e-20\t100.0\tfull\n")
        dk = self._write_tsv("dk.tsv", "gene_id\tpredict_label\tdeepkoala_score\tdeepkoala_threshold\tdeepkoala_annotate\ng1\tK00001\t0.95\t0.5\t*\n")
        en = self._write_tsv("en.tsv", "#query\tkegg_ko\tscore\tevalue\ng1\tK00001\t200.0\t1e-30\n")

        res = integrate_annotations(kofam_tsv=kf, deepkoala_tsv=dk, eggnog_tsv=en)
        self.assertEqual(res.summary.height, 1)
        row = res.summary.row(0, named=True)
        self.assertEqual(row["gene_id"], "g1")
        self.assertEqual(row["accepted_ko"], "K00001")
        self.assertEqual(row["alternative_kos"], "-")
        self.assertEqual(row["consensus_level"], "unanimous")
        self.assertEqual(row["evidence"], "deepkoala,eggnog,kofam")

        ev = res.evidence
        self.assertEqual(len(ev), 3)
        self.assertTrue((ev["cross_method_status"] == "accepted").all())

    def test_majority_3_tools(self):
        # 2 agree on K00001, eggnog calls K00002
        kf = self._write_tsv("kf.tsv", "gene_id\tko\tassignment\tbit_score\te_value\tthreshold\tscore_type\ng1\tK00001\tthreshold\t150.0\t1e-20\t100.0\tfull\n")
        dk = self._write_tsv("dk.tsv", "gene_id\tpredict_label\tdeepkoala_score\tdeepkoala_threshold\tdeepkoala_annotate\ng1\tK00001\t0.95\t0.5\t*\n")
        en = self._write_tsv("en.tsv", "#query\tkegg_ko\tscore\tevalue\ng1\tK00002\t200.0\t1e-30\n")

        res = integrate_annotations(kofam_tsv=kf, deepkoala_tsv=dk, eggnog_tsv=en)
        row = res.summary.row(0, named=True)
        self.assertEqual(row["accepted_ko"], "K00001")
        self.assertEqual(row["alternative_kos"], "K00002")
        self.assertEqual(row["consensus_level"], "majority")
        self.assertEqual(row["evidence"], "deepkoala,kofam")

        ev = res.evidence
        k1_ev = ev.filter(pl.col("ko") == "K00001")
        self.assertTrue((k1_ev["cross_method_status"] == "accepted").all())
        k2_ev = ev.filter(pl.col("ko") == "K00002")
        self.assertEqual(k2_ev.row(0, named=True)["cross_method_status"], "alternative")

    def test_conflict_multiple_3_tools(self):
        kf = self._write_tsv("kf.tsv", "gene_id\tko\tassignment\tbit_score\te_value\tthreshold\tscore_type\ng1\tK00001\tthreshold\t150.0\t1e-20\t100.0\tfull\n")
        dk = self._write_tsv("dk.tsv", "gene_id\tpredict_label\tdeepkoala_score\tdeepkoala_threshold\tdeepkoala_annotate\ng1\tK00002\t0.95\t0.5\t*\n")
        en = self._write_tsv("en.tsv", "#query\tkegg_ko\tscore\tevalue\ng1\tK00003\t200.0\t1e-30\n")

        res = integrate_annotations(kofam_tsv=kf, deepkoala_tsv=dk, eggnog_tsv=en, conflict_strategy="multiple")
        row = res.summary.row(0, named=True)
        self.assertEqual(row["accepted_ko"], "-")
        self.assertEqual(row["alternative_kos"], "K00001,K00002,K00003")
        self.assertEqual(row["consensus_level"], "conflict")
        self.assertEqual(row["evidence"], "deepkoala,eggnog,kofam")

        ev = res.evidence
        self.assertTrue((ev["cross_method_status"] == "conflict").all())

    def test_conflict_priority_3_tools(self):
        kf = self._write_tsv("kf.tsv", "gene_id\tko\tassignment\tbit_score\te_value\tthreshold\tscore_type\ng1\tK00001\tthreshold\t150.0\t1e-20\t100.0\tfull\n")
        dk = self._write_tsv("dk.tsv", "gene_id\tpredict_label\tdeepkoala_score\tdeepkoala_threshold\tdeepkoala_annotate\ng1\tK00002\t0.95\t0.5\t*\n")
        en = self._write_tsv("en.tsv", "#query\tkegg_ko\tscore\tevalue\ng1\tK00003\t200.0\t1e-30\n")

        res = integrate_annotations(kofam_tsv=kf, deepkoala_tsv=dk, eggnog_tsv=en, conflict_strategy="priority")
        row = res.summary.row(0, named=True)
        self.assertEqual(row["accepted_ko"], "K00001")
        self.assertEqual(row["alternative_kos"], "K00002,K00003")
        self.assertEqual(row["consensus_level"], "conflict_priority")
        self.assertEqual(row["evidence"], "kofam")

    def test_conflict_priority_eggnog_over_deepkoala(self):
        # KOfam did not call, eggNOG K00003, DeepKOALA K00002
        dk = self._write_tsv("dk.tsv", "gene_id\tpredict_label\tdeepkoala_score\tdeepkoala_threshold\tdeepkoala_annotate\ng1\tK00002\t0.95\t0.5\t*\n")
        en = self._write_tsv("en.tsv", "#query\tkegg_ko\tscore\tevalue\ng1\tK00003\t200.0\t1e-30\n")

        res = integrate_annotations(deepkoala_tsv=dk, eggnog_tsv=en, conflict_strategy="priority")
        row = res.summary.row(0, named=True)
        self.assertEqual(row["accepted_ko"], "K00003")
        self.assertEqual(row["alternative_kos"], "K00002")
        self.assertEqual(row["consensus_level"], "conflict_priority")
        self.assertEqual(row["evidence"], "eggnog")

    def test_single_tool_without_candidate(self):
        kf = self._write_tsv("kf.tsv", "gene_id\tko\tassignment\tbit_score\te_value\tthreshold\tscore_type\ng1\tK00001\tthreshold\t150.0\t1e-20\t100.0\tfull\n")
        res = integrate_annotations(kofam_tsv=kf)
        row = res.summary.row(0, named=True)
        self.assertEqual(row["accepted_ko"], "K00001")
        self.assertEqual(row["consensus_level"], "single_tool")
        self.assertEqual(row["evidence"], "kofam")

    def test_single_tool_with_candidate(self):
        kf = self._write_tsv("kf.tsv", "gene_id\tko\tassignment\tbit_score\te_value\tthreshold\tscore_type\ng1\tK00001\tthreshold\t150.0\t1e-20\t100.0\tfull\n")
        dk = self._write_tsv("dk.tsv", "gene_id\tpredict_label\tdeepkoala_score\tdeepkoala_threshold\ng1\tK00001\t0.3\t0.5\n")

        res = integrate_annotations(kofam_tsv=kf, deepkoala_tsv=dk)
        row = res.summary.row(0, named=True)
        self.assertEqual(row["accepted_ko"], "K00001")
        self.assertEqual(row["consensus_level"], "single_tool_with_candidate")
        self.assertEqual(row["evidence"], "kofam,deepkoala(candidate)")

        ev = res.evidence
        dk_ev = ev.filter(pl.col("method") == "deepkoala").row(0, named=True)
        self.assertEqual(dk_ev["cross_method_status"], "rescued")

    def test_zero_calls_kofam_rescue_alone(self):
        kf = self._write_tsv("kf.tsv", "gene_id\tko\tassignment\tbit_score\te_value\tthreshold\tscore_type\ng1\tK00001\trescued\t80.0\t1e-6\t100.0\tfull\n")
        res = integrate_annotations(kofam_tsv=kf)
        row = res.summary.row(0, named=True)
        self.assertEqual(row["accepted_ko"], "K00001")
        self.assertEqual(row["consensus_level"], "single_tool")
        self.assertEqual(row["evidence"], "kofam(rescued)")

        ev = res.evidence
        self.assertEqual(ev.row(0, named=True)["cross_method_status"], "heuristic_rescued")

    def test_zero_calls_kofam_rescue_with_eggnog_candidate(self):
        kf = self._write_tsv("kf.tsv", "gene_id\tko\tassignment\tbit_score\te_value\tthreshold\tscore_type\ng1\tK00001\trescued\t80.0\t1e-6\t100.0\tfull\n")
        en = self._write_tsv("en.tsv", "#query\tkegg_ko\tscore\tevalue\ng1\tK00001\t40.0\t1e-2\n")

        res = integrate_annotations(kofam_tsv=kf, eggnog_tsv=en)
        row = res.summary.row(0, named=True)
        self.assertEqual(row["accepted_ko"], "K00001")
        self.assertEqual(row["consensus_level"], "dual_candidate")
        self.assertEqual(row["evidence"], "eggnog(candidate),kofam(rescued)")

    def test_zero_calls_kofam_rescue_with_deepkoala_candidate(self):
        kf = self._write_tsv("kf.tsv", "gene_id\tko\tassignment\tbit_score\te_value\tthreshold\tscore_type\ng1\tK00001\trescued\t80.0\t1e-6\t100.0\tfull\n")
        dk = self._write_tsv("dk.tsv", "gene_id\tpredict_label\tdeepkoala_score\tdeepkoala_threshold\ng1\tK00001\t0.3\t0.5\n")

        res = integrate_annotations(kofam_tsv=kf, deepkoala_tsv=dk)
        row = res.summary.row(0, named=True)
        self.assertEqual(row["accepted_ko"], "K00001")
        self.assertEqual(row["consensus_level"], "dual_candidate")
        self.assertEqual(row["evidence"], "deepkoala(candidate),kofam(rescued)")

    def test_zero_calls_kofam_rescue_with_both_candidates(self):
        kf = self._write_tsv("kf.tsv", "gene_id\tko\tassignment\tbit_score\te_value\tthreshold\tscore_type\ng1\tK00001\trescued\t80.0\t1e-6\t100.0\tfull\n")
        dk = self._write_tsv("dk.tsv", "gene_id\tpredict_label\tdeepkoala_score\tdeepkoala_threshold\ng1\tK00001\t0.3\t0.5\n")
        en = self._write_tsv("en.tsv", "#query\tkegg_ko\tscore\tevalue\ng1\tK00001\t40.0\t1e-2\n")

        res = integrate_annotations(kofam_tsv=kf, deepkoala_tsv=dk, eggnog_tsv=en)
        row = res.summary.row(0, named=True)
        self.assertEqual(row["accepted_ko"], "K00001")
        self.assertEqual(row["consensus_level"], "dual_candidate")
        self.assertEqual(row["evidence"], "deepkoala(candidate),eggnog(candidate),kofam(rescued)")

    def test_zero_calls_kofam_rescue_precedence_over_dk_en_candidates(self):
        # User specified: Kofam rescue in any form first (even alone) over DK & EN candidates
        kf = self._write_tsv("kf.tsv", "gene_id\tko\tassignment\tbit_score\te_value\tthreshold\tscore_type\ng1\tK00001\trescued\t80.0\t1e-6\t100.0\tfull\n")
        dk = self._write_tsv("dk.tsv", "gene_id\tpredict_label\tdeepkoala_score\tdeepkoala_threshold\ng1\tK00002\t0.3\t0.5\n")
        en = self._write_tsv("en.tsv", "#query\tkegg_ko\tscore\tevalue\ng1\tK00002\t40.0\t1e-2\n")

        res = integrate_annotations(kofam_tsv=kf, deepkoala_tsv=dk, eggnog_tsv=en)
        row = res.summary.row(0, named=True)
        self.assertEqual(row["accepted_ko"], "K00001")
        self.assertEqual(row["consensus_level"], "single_tool")
        self.assertEqual(row["evidence"], "kofam(rescued)")

    def test_zero_calls_dk_and_en_candidate_agree(self):
        # No kofam rescue: DeepKOALA & eggNOG sub-threshold candidates agree
        dk = self._write_tsv("dk.tsv", "gene_id\tpredict_label\tdeepkoala_score\tdeepkoala_threshold\ng1\tK00002\t0.3\t0.5\n")
        en = self._write_tsv("en.tsv", "#query\tkegg_ko\tscore\tevalue\ng1\tK00002\t40.0\t1e-2\n")

        res = integrate_annotations(deepkoala_tsv=dk, eggnog_tsv=en)
        row = res.summary.row(0, named=True)
        self.assertEqual(row["accepted_ko"], "K00002")
        self.assertEqual(row["consensus_level"], "dual_candidate")
        self.assertEqual(row["evidence"], "deepkoala(candidate),eggnog(candidate)")

    def test_zero_calls_unannotated(self):
        dk = self._write_tsv("dk.tsv", "gene_id\tpredict_label\tdeepkoala_score\tdeepkoala_threshold\ng1\tK00001\t0.3\t0.5\n")
        en = self._write_tsv("en.tsv", "#query\tkegg_ko\tscore\tevalue\ng1\tK00002\t40.0\t1e-2\n")

        res = integrate_annotations(deepkoala_tsv=dk, eggnog_tsv=en)
        row = res.summary.row(0, named=True)
        self.assertEqual(row["accepted_ko"], "-")
        self.assertEqual(row["alternative_kos"], "-")
        self.assertEqual(row["consensus_level"], "unannotated")
        self.assertEqual(row["evidence"], "-")

    def test_eggnog_disambiguation(self):
        # eggNOG multi-KO K00001,K00002 disambiguated against KOfam calling K00001
        kf = self._write_tsv("kf.tsv", "gene_id\tko\tassignment\tbit_score\te_value\tthreshold\tscore_type\ng1\tK00001\tthreshold\t150.0\t1e-20\t100.0\tfull\n")
        en = self._write_tsv("en.tsv", "#query\tkegg_ko\tscore\tevalue\ng1\tK00001,K00002\t200.0\t1e-30\n")

        res = integrate_annotations(kofam_tsv=kf, eggnog_tsv=en, eggnog_filter_multi="disambiguate")
        row = res.summary.row(0, named=True)
        self.assertEqual(row["accepted_ko"], "K00001")
        self.assertEqual(row["alternative_kos"], "K00002")
        self.assertEqual(row["consensus_level"], "unanimous")
        self.assertEqual(row["evidence"], "eggnog,kofam")

        ev = res.evidence
        k2_rec = ev.filter((pl.col("method") == "eggnog") & (pl.col("ko") == "K00002")).row(0, named=True)
        self.assertEqual(k2_rec["cross_method_status"], "disambiguated_dropped")

    def test_eggnog_filter_multi_none(self):
        kf = self._write_tsv("kf.tsv", "gene_id\tko\tassignment\tbit_score\te_value\tthreshold\tscore_type\ng1\tK00001\tthreshold\t150.0\t1e-20\t100.0\tfull\n")
        en = self._write_tsv("en.tsv", "#query\tkegg_ko\tscore\tevalue\ng1\tK00001,K00002\t200.0\t1e-30\n")

        res = integrate_annotations(kofam_tsv=kf, eggnog_tsv=en, eggnog_filter_multi="none")
        row = res.summary.row(0, named=True)
        self.assertEqual(row["accepted_ko"], "K00001")
        # Under "none", K00002 is not disambiguated away, so it stays in alternative_kos
        self.assertEqual(row["alternative_kos"], "K00002")

    def test_fasta_gene_universe_and_ordering(self):
        fasta = self._write_tsv("prots.faa", ">g2 some desc\nMKLL\n>g1 other desc\nMKLF\n>g3 third\nMKLA\n")
        kf = self._write_tsv("kf.tsv", "gene_id\tko\tassignment\tbit_score\te_value\tthreshold\tscore_type\ng1\tK00001\tthreshold\t150.0\t1e-20\t100.0\tfull\n")

        res = integrate_annotations(protein_fasta=fasta, kofam_tsv=kf)
        self.assertEqual(res.summary["gene_id"].to_list(), ["g2", "g1", "g3"])
        g2_row = res.summary.filter(pl.col("gene_id") == "g2").row(0, named=True)
        self.assertEqual(g2_row["consensus_level"], "unannotated")
        self.assertEqual(g2_row["accepted_ko"], "-")

    def test_read_fasta_ids_keeps_order_and_rejects_duplicates(self):
        fasta = self._write_tsv("ids.faa", ">g2 desc\nM\n>g1\nM\n")
        self.assertEqual(read_fasta_ids(fasta), ["g2", "g1"])
        fasta = self._write_tsv("dup_ids.faa", ">g2 desc\nM\n>g1\nM\n>g2 again\nM\n")
        with self.assertRaisesRegex(ValueError, "1 duplicate gene ID\\(s\\): g2"):
            read_fasta_ids(fasta)

    def test_duplicate_fasta_ids_rejected(self):
        fasta = self._write_tsv("dup.faa", ">g1\nM\n>g2\nM\n>g1\nM\n")
        kf = self._write_tsv("kf.tsv", "gene_id\tko\tassignment\ng1\tK00001\tthreshold\n")
        with self.assertRaisesRegex(ValueError, "1 duplicate gene ID\\(s\\): g1"):
            integrate_annotations(protein_fasta=fasta, kofam_tsv=kf)

    def test_unreadable_ko_list_warns(self):
        # A directory in place of the file raises OSError on open.
        bad = self.tmp / "ko_list"
        bad.mkdir()
        self.assertEqual(load_ko_definitions(None), {})
        self.assertEqual(load_ko_definitions(self.tmp / "missing"), {})
        with unittest.mock.patch("pathlib.Path.is_file", return_value=True):
            with self.assertWarns(RuntimeWarning):
                self.assertEqual(load_ko_definitions(bad), {})

    def test_export_tsv_and_evidence(self):
        kf = self._write_tsv("kf.tsv", "gene_id\tko\tassignment\tbit_score\te_value\tthreshold\tscore_type\ng1\tK00001\tthreshold\t150.0\t1e-20\t100.0\tfull\n")
        out_tsv = self.tmp / "output.tsv"

        integrate_annotations(kofam_tsv=kf, output_tsv=out_tsv)
        self.assertTrue(out_tsv.is_file())
        default_ev = self.tmp / "kolach_evidence.tsv"
        self.assertTrue(default_ev.is_file())

        out_lines = out_tsv.read_text(encoding="utf-8").splitlines()
        self.assertIn("accepted_ko", out_lines[0])
        self.assertIn("g1\tK00001", out_lines[1])

        ev_lines = default_ev.read_text(encoding="utf-8").splitlines()
        self.assertIn("cross_method_status", ev_lines[0])
        self.assertIn("accepted", ev_lines[1])

    def test_summary_and_evidence_need_distinct_destinations(self):
        output = self.tmp / "kolach_evidence.tsv"
        with self.assertRaisesRegex(ValueError, "different files"):
            integrate_annotations(output_tsv=output)
        self.assertFalse(output.exists())

        output.write_bytes(b"existing output\n")
        symlink, hardlink = self.tmp / "link.tsv", self.tmp / "hardlink.tsv"
        symlink.symlink_to(output)
        hardlink.hardlink_to(output)
        for evidence in [output, symlink, hardlink]:
            with self.subTest(evidence=evidence), self.assertRaisesRegex(ValueError, "different files"):
                integrate_annotations(output_tsv=output, evidence_tsv=evidence)
            self.assertEqual(output.read_bytes(), b"existing output\n")

    def test_consensus_across_decision_batches(self):
        genes = [f"gene_{i}" for i in range(8193)]
        fasta = self.tmp / "proteins.faa"
        fasta.write_text("".join(f">{gene}\nM\n" for gene in genes))
        labels = self._write_tsv("dk.tsv", "name\tpredict_label\n"
                                 "gene_8192\tK00002\ngene_8191\tK00001\n")
        eggnog = self._write_tsv("en.tsv", "#query\tkegg_ko\tscore\tevalue\n"
                                 "gene_8191\tK00001\t100\t0\n")
        result = integrate_annotations(protein_fasta=fasta, deepkoala_tsv=labels, eggnog_tsv=eggnog)
        self.assertEqual(result.summary["gene_id"].to_list(), genes)
        self.assertEqual(result.summary["accepted_ko"].tail(3).to_list(), ["-", "K00001", "K00002"])
        self.assertEqual(result.evidence.select("gene_id", "method", "consensus_level").rows(), [
            ("gene_8191", "deepkoala", "unanimous"), ("gene_8191", "eggnog", "unanimous"),
            ("gene_8192", "deepkoala", "single_tool"),
        ])

    def test_missing_files_raises_filenotfound(self):
        with self.assertRaises(FileNotFoundError):
            integrate_annotations(kofam_tsv=self.tmp / "nonexistent.tsv")

    def test_master_ko_list_precedence(self):
        db_dir = self.tmp / "db"
        (db_dir / "kofam").mkdir(parents=True)
        (db_dir / "kofam" / "ko_list").write_text("K00001\tMaster alcohol dehydrogenase\n", encoding="utf-8")

        kf = self._write_tsv(
            "kf.tsv",
            "gene_id\tko\tassignment\tbit_score\te_value\tthreshold\tscore_type\tdefinition\ng1\tK00001\tthreshold\t150.0\t1e-20\t100.0\tfull\tKOfam profile definition\n",
        )
        res = integrate_annotations(kofam_tsv=kf, database_dir=db_dir)
        row = res.summary.row(0, named=True)
        self.assertEqual(row["definition"], "Master alcohol dehydrogenase")

    def test_deepkoala_simple_two_column(self):
        dk = self._write_tsv("dk.tsv", "name\tpredict_label\ng1\tK00001\n")
        res = integrate_annotations(deepkoala_tsv=dk)
        row = res.summary.row(0, named=True)
        self.assertEqual(row["accepted_ko"], "K00001")
        self.assertEqual(row["consensus_level"], "single_tool")
        ev = res.evidence
        self.assertEqual(ev.row(0, named=True)["score_type"], "upstream_filtered")

    def test_multi_ko_agreement_alternative_routing(self):
        # Tools agree on multi-KO: accepted_ko must be '-' according to strict single-KO policy
        kf = self._write_tsv("kf.tsv", "gene_id\tko\tassignment\tbit_score\te_value\tthreshold\tscore_type\ng1\tK00001\tthreshold\t150.0\t1e-20\t100.0\tfull\ng1\tK00002\tthreshold\t160.0\t1e-20\t100.0\tfull\n")
        dk = self._write_tsv("dk.tsv", "gene_id\tpredict_label\tdeepkoala_score\tdeepkoala_threshold\tdeepkoala_annotate\ng1\tK00001,K00002\t0.95\t0.5\t*\n")

        res = integrate_annotations(kofam_tsv=kf, deepkoala_tsv=dk)
        row = res.summary.row(0, named=True)
        self.assertEqual(row["accepted_ko"], "-")
        self.assertEqual(row["alternative_kos"], "K00001,K00002")
        self.assertEqual(row["consensus_level"], "unanimous")

    def test_partial_multiko_agreement(self):
        # One tool calls a multi-KO set {K1,K2}, another corroborates only K1 (2 tools):
        # K1 is accepted, K2 is an unselected majority-ordained alternative.
        kf = self._write_tsv("kf.tsv", "gene_id\tko\tassignment\tbit_score\te_value\tthreshold\tscore_type\ng1\tK00001\tthreshold\t150.0\t1e-20\t100.0\tfull\ng1\tK00002\tthreshold\t160.0\t1e-20\t100.0\tfull\n")
        dk = self._write_tsv("dk.tsv", "gene_id\tpredict_label\tdeepkoala_score\tdeepkoala_threshold\tdeepkoala_annotate\ng1\tK00001\t0.95\t0.5\t*\n")

        res = integrate_annotations(kofam_tsv=kf, deepkoala_tsv=dk)
        row = res.summary.row(0, named=True)
        self.assertEqual(row["accepted_ko"], "K00001")
        self.assertEqual(row["alternative_kos"], "K00002")
        self.assertEqual(row["consensus_level"], "unanimous")

    def test_tied_majority_two_kos(self):
        # 3 tools, 2 KOs each backed by exactly 2 tools: no single winner. The gene is
        # still 'majority' but accepted_ko is '-' and both KOs go to alternative_kos.
        kf = self._write_tsv("kf.tsv", "gene_id\tko\tassignment\tbit_score\te_value\tthreshold\tscore_type\ng1\tK00001\tthreshold\t150.0\t1e-20\t100.0\tfull\ng1\tK00002\tthreshold\t160.0\t1e-20\t100.0\tfull\n")
        dk = self._write_tsv("dk.tsv", "gene_id\tpredict_label\tdeepkoala_score\tdeepkoala_threshold\tdeepkoala_annotate\ng1\tK00002\t0.95\t0.5\t*\n")
        en = self._write_tsv("en.tsv", "#query\tkegg_ko\tscore\tevalue\ng1\tK00001\t200.0\t1e-30\n")

        res = integrate_annotations(kofam_tsv=kf, deepkoala_tsv=dk, eggnog_tsv=en)
        row = res.summary.row(0, named=True)
        self.assertEqual(row["consensus_level"], "majority")
        self.assertEqual(row["accepted_ko"], "-")
        self.assertEqual(row["alternative_kos"], "K00001,K00002")
        self.assertEqual(row["evidence"], "deepkoala,eggnog,kofam")

    def test_rescued_alternative_preserves_provenance(self):
        # A KOfam rescue that loses consensus remains an alternative with its
        # heuristic rescue provenance in both evidence status fields.
        kf = self._write_tsv("kf.tsv", "gene_id\tko\tassignment\tbit_score\te_value\tthreshold\tscore_type\ng1\tK00002\trescued\t80.0\t1e-6\t100.0\tfull\n")
        dk = self._write_tsv("dk.tsv", "gene_id\tpredict_label\tdeepkoala_score\tdeepkoala_threshold\tdeepkoala_annotate\ng1\tK00001\t0.95\t0.5\t*\n")

        res = integrate_annotations(kofam_tsv=kf, deepkoala_tsv=dk)
        row = res.summary.row(0, named=True)
        self.assertEqual(row["accepted_ko"], "K00001")
        self.assertEqual(row["consensus_level"], "single_tool")

        ev = res.evidence
        k2 = ev.filter((pl.col("method") == "kofam") & (pl.col("ko") == "K00002")).row(0, named=True)
        self.assertEqual(k2["original_status"], "heuristic_rescued")
        self.assertEqual(row["alternative_kos"], "K00002")
        self.assertEqual(k2["cross_method_status"], "heuristic_rescued")

    def test_eggnog_extra_annotations_retained_and_defaulted(self):
        fasta = self._write_tsv("prots.faa", ">g1\nM\n>g2\nM\n>g3\nM\n")
        en = self._write_tsv(
            "en.tsv",
            "#query\tKEGG_ko\tscore\tevalue\tPFAMs\tCOG_category\tEC\tPreferred_name\n"
            "g1\tK00001\t200.0\t1e-30\tADH_N,ADH_zinc_N\tC\t1.1.1.1\tadhP\n"
            "g1\tK00002\t100.0\t1e-10\tOTHER_PFAM\tS\t2.2.2.2\tother\n"
            "g2\t-\t120.0\t1e-15\tDUF433\tCOG2442\t-\t-\n",
        )
        res = integrate_annotations(protein_fasta=fasta, eggnog_tsv=en)
        rows = {row["gene_id"]: row for row in res.summary.iter_rows(named=True)}

        # g1 gets the best-scoring eggNOG row's supplementary fields.
        self.assertEqual(rows["g1"]["eggnog_pfams"], "ADH_N,ADH_zinc_N")
        self.assertEqual(rows["g1"]["eggnog_cog_category"], "C")
        self.assertEqual(rows["g1"]["eggnog_ec"], "1.1.1.1")
        self.assertEqual(rows["g1"]["eggnog_preferred_name"], "adhP")

        # g2 has no KO in eggNOG, yet still retains its PFAM and COG annotations.
        self.assertEqual(rows["g2"]["accepted_ko"], "-")
        self.assertEqual(rows["g2"]["eggnog_pfams"], "DUF433")
        self.assertEqual(rows["g2"]["eggnog_cog_category"], "COG2442")
        self.assertEqual(rows["g2"]["eggnog_ec"], "-")
        self.assertEqual(rows["g2"]["eggnog_preferred_name"], "-")

        # g3 has no eggNOG hit at all -> all default to '-'.
        for col in ("eggnog_pfams", "eggnog_cog_category", "eggnog_ec", "eggnog_preferred_name"):
            self.assertEqual(rows["g3"][col], "-")

        # Without eggNOG input, all four columns exist and default to '-'.
        no_en = integrate_annotations(protein_fasta=fasta)
        for col in ("eggnog_pfams", "eggnog_cog_category", "eggnog_ec", "eggnog_preferred_name"):
            self.assertIn(col, no_en.summary.columns)
            self.assertEqual(no_en.summary[col].to_list(), ["-", "-", "-"])

    def test_irregular_tool_tables_and_numeric_edge_cases(self):
        # Short rows padded, space-only lines skipped, NA tokens treated as missing,
        # overflowing literals (1e400) treated as missing, signed zero preserved.
        kf = self.tmp / "irregular_kf.tsv"
        kf.write_text(
            "\ufeffgene_id\tko\tassignment\tscore_type\tbit_score\tthreshold\te_value\n"
            "g1\tK00001\tNA\tfull\t-0.0\t-1\t0\n"
            "   \n"
            "g2\tK00002\tthreshold\tfull\t1e400\t100\tinf\n"
            "g3\tK00003\n",
            encoding="utf-8",
        )
        res = integrate_annotations(kofam_tsv=kf)
        ev = {row["gene_id"]: row for row in res.evidence.iter_rows(named=True)}
        self.assertEqual(ev["g1"]["bit_score"], "-0.0")
        self.assertEqual(ev["g1"]["original_status"], "threshold_passing")
        self.assertEqual(ev["g2"]["bit_score"], "-")
        self.assertEqual(ev["g2"]["e_value"], "inf")
        self.assertEqual(ev["g3"]["original_status"], "unknown")

        # Wider first row shifts leading fields into an implicit index; wider later row raises.
        wide_first = self._write_tsv(
            "wide_first.tsv",
            "gene_id\tko\tbit_score\tthreshold\n"
            "idx1\tg1\tK00001\t200\t100\n"
            "idx2\tg2\tK00002\n",
        )
        wf_res = integrate_annotations(kofam_tsv=wide_first)
        self.assertEqual(wf_res.summary["gene_id"].to_list(), ["g1", "g2"])

        wide_later = self._write_tsv(
            "wide_later.tsv",
            "gene_id\tko\tbit_score\tthreshold\n"
            "g1\tK00001\t200\t100\n"
            "g2\tK00002\t1\t2\t3\n",
        )
        with self.assertRaises(ValueError):
            integrate_annotations(kofam_tsv=wide_later)

        # Unterminated quote raises ValueError.
        bad_quote = self.tmp / "bad_quote.tsv"
        bad_quote.write_text('gene_id\tko\tdefinition\ng1\tK00001\t"open\ng2\tK00002\tx\n', encoding="utf-8")
        with self.assertRaises(ValueError):
            integrate_annotations(kofam_tsv=bad_quote)

        # Duplicate column names: suffixed for KOfam, rejected for eggNOG.
        dup_kf = self._write_tsv("dup_kf.tsv", "gene_id\tko\tko\tthreshold\ng1\tK00001\tK00002\t100\n")
        self.assertEqual(integrate_annotations(kofam_tsv=dup_kf).evidence["ko"].to_list(), ["K00001"])
        dup_en = self._write_tsv("dup_en.tsv", "#query\tscore\tevalue\tKEGG_ko\tquery\ng1\t200\t1e-30\tK00001\tq\n")
        with self.assertRaises(ValueError):
            integrate_annotations(eggnog_tsv=dup_en)

        # Compression inference (.bz2 and .gz).
        bz2_kf = self.tmp / "kf.tsv.bz2"
        with bz2.open(bz2_kf, "wt", encoding="utf-8") as stream:
            stream.write("gene_id\tko\tassignment\ng1\tK00001\tthreshold\n")
        self.assertEqual(integrate_annotations(kofam_tsv=bz2_kf).summary["accepted_ko"].to_list(), ["K00001"])
        gz_dk = self.tmp / "dk.tsv.gz"
        with gzip.open(gz_dk, "wt", encoding="utf-8") as stream:
            stream.write("name\tpredict_label\ng1\tK00002\n")
        self.assertEqual(integrate_annotations(deepkoala_tsv=gz_dk).summary["accepted_ko"].to_list(), ["K00002"])

    def test_tool_table_archives_and_large_fields(self):
        limit = csv.field_size_limit()
        table = self._write_tsv("labels.tsv", "name\tpredict_label\tprobability\tthreshold\tnotes\n"
                                f"g1\tK00002\t1\t0.5\t{'x' * (limit + 1)}")
        archive_zip = self.tmp / "labels.tsv.zip"
        with zipfile.ZipFile(archive_zip, "w") as archive:
            archive.write(table, arcname=table.name)
        archive_tar = self.tmp / "labels.tsv.tar.gz"
        with tarfile.open(archive_tar, "w:gz") as archive:
            archive.add(table, arcname=table.name)
        for path in (table, archive_zip, archive_tar):
            with self.subTest(path=path):
                result = integrate_annotations(deepkoala_tsv=path)
                self.assertEqual(result.summary["accepted_ko"].to_list(), ["K00002"])
                self.assertEqual(csv.field_size_limit(), limit)


if __name__ == "__main__":
    unittest.main()

