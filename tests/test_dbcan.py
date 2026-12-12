"""dbCAN conversion, workflow, and KO-consensus regression checks."""
import argparse
import csv
import json
import os
from pathlib import Path
import re
import shutil
import subprocess
import sys
import tempfile
import unittest
from unittest.mock import patch

import polars as pl
from polars.testing import assert_frame_equal

from kolach.analysis.integrate import integrate_annotations
from kolach.methods import dbcan


def native_fixture(directory, empty=False):
    directory = Path(directory)
    directory.mkdir(parents=True, exist_ok=True)
    hmm_cols = ["HMM Name", "Target Name", "Target From", "Target To", "i-Evalue", "Coverage"]
    sub_cols = ["Subfam Name", "Target Name", "Target From", "Target To", "i-Evalue", "Coverage",
                "Subfam Composition", "Subfam EC", "Substrate"]
    dia_cols = ["Gene ID", "CAZy ID", "Gene Start", "Gene End", "E Value", "Bit Score"]
    overview_cols = ["Gene ID", "#ofTools", "Recommend Results"]
    tables = [
        ("dbCAN_hmm_results.tsv", hmm_cols,
         [["GH13.hmm", "001", "1", "100", "1e-30", "0.8"],
          ["GH5.hmm", "001", "110", "210", "1e-20", "0.7"]]),
        ("dbCANsub_hmm_results.tsv", sub_cols,
         [["GH13_e1", "001", "1", "100", "1e-30", "0.8", "100", "3.2.1.1:10", "starch"],
          ["GH5_e2", "001", "110", "210", "1e-20", "0.7", "20", "3.2.1.4:3", "cellulose"]]),
        ("diamond.out", dia_cols, [["001", "AA12345.1|GH13|CBM20", "1", "210", "1e-120", "400"]]),
        ("overview.tsv", overview_cols, [["001", "3", "GH13_e1|GH5_e2"]]),
    ]
    for name, columns, values in tables:
        dbcan.write_table(directory / name, columns, [] if empty else [dict(zip(columns, row)) for row in values])


GENE_TOKEN = re.compile(r"(?<![\w.])001(?![\w.])")


def search_fixture(directory):
    """Write the native fixture using the reversible IDs from gene_ids.tsv."""
    directory = Path(directory)
    native_fixture(directory)
    with open(directory / "gene_ids.tsv") as handle:
        search = {row["gene_id"]: row["search_id"] for row in csv.DictReader(handle, delimiter="\t")}
    for name in ("dbCAN_hmm_results.tsv", "dbCANsub_hmm_results.tsv", "diamond.out", "overview.tsv"):
        path = directory / name
        path.write_text(GENE_TOKEN.sub(search["001"], path.read_text()))


def fake_run(command, log):
    search_fixture(command[command.index("--output_dir") + 1])
    Path(log).touch()


def symlinks_supported():
    with tempfile.TemporaryDirectory() as directory:
        try:
            (Path(directory) / "link").symlink_to(directory, target_is_directory=True)
        except OSError:
            return False
    return True


class TestDbcan(unittest.TestCase):
    def setUp(self):
        self.temp = tempfile.TemporaryDirectory()
        self.addCleanup(self.temp.cleanup)
        self.root = Path(self.temp.name)
        self.native = self.root / "native"
        native_fixture(self.native)
        self.fasta = self.root / "proteins.faa"
        self.fasta.write_text(">001\n" + "A" * 220 + "\n>empty\nAAAA\n")

    def summary(self):
        rows, _ = dbcan.parse_outputs(self.native, ["001", "empty"])
        path = self.root / "dbcan.tsv"
        dbcan.write_table(path, ["gene_id", *dbcan.SUMMARY_COLUMNS], rows)
        return path

    def test_domains_and_correlated_pairs(self):
        rows, evidence = dbcan.parse_outputs(self.native, ["001", "empty"])
        self.assertEqual(len(evidence), 5)
        self.assertEqual(rows[0]["dbcan_id"], "GH13;GH5")
        self.assertEqual(rows[0]["dbcan_family_ec"], "GH13;EC:3.2.1.1|GH5;EC:3.2.1.4")
        self.assertNotIn("GH13;EC:3.2.1.4", rows[0]["dbcan_family_ec"])
        self.assertEqual(rows[0]["dbcan_cazy_id"], "CBM20;GH13")
        self.assertEqual(rows[0]["dbcan_recommended"], "GH13_e1|GH5_e2")
        self.assertEqual(rows[1]["dbcan_tools_count"], "0")
        self.assertEqual(rows[1]["dbcan_id"], "-")
        self.assertEqual(json.loads(evidence[0]["source_row"])["Target Name"], "001")

    def test_empty_native_tables_are_valid(self):
        native_fixture(self.native, empty=True)
        rows, evidence = dbcan.parse_outputs(self.native, ["001", "empty"])
        self.assertFalse(evidence)
        self.assertTrue(all(row["dbcan_tools_count"] == "0" for row in rows))

    def test_reversible_search_ids(self):
        mapping = dbcan.prepare_input(self.fasta, self.native, ["001", "empty"])
        self.assertEqual(mapping["kolach_dbcan_00000000"], "001")
        self.assertTrue((self.native / "input.faa").read_text().startswith(">kolach_dbcan_00000000\n"))
        for path in self.native.glob("*"):
            if path.name in {"input.faa", "gene_ids.tsv"}:
                continue
            path.write_text(path.read_text().replace("001", "kolach_dbcan_00000000"))
        rows, evidence = dbcan.parse_outputs(self.native, ["001", "empty"], mapping)
        self.assertEqual(rows[0]["gene_id"], "001")
        self.assertTrue(all(row["gene_id"] == "001" for row in evidence))
        with self.assertRaises(ValueError):
            dbcan.parse_outputs(self.native, ["001", "001"])

    def test_missing_and_malformed_results_fail(self):
        for text in ["bad\theader\n", "Gene ID\t#ofTools\tRecommend Results\n001\t3\n",
                     "Gene ID\t#ofTools\tRecommend Results\n001\tnan\tGH13\n",
                     "Gene ID\t#ofTools\tRecommend Results\n001\t2\tGH13\n"]:
            with self.subTest(text=text):
                (self.native / "overview.tsv").write_text(text)
                with self.assertRaises(ValueError):
                    dbcan.parse_outputs(self.native, ["001", "empty"])
        (self.native / "overview.tsv").unlink()
        with self.assertRaises(FileNotFoundError):
            dbcan.parse_outputs(self.native, ["001", "empty"])

    def test_unknown_gene_and_duplicate_overview_fail(self):
        with self.assertRaises(ValueError):
            dbcan.parse_outputs(self.native, ["other"])
        with open(self.native / "overview.tsv", "a") as handle:
            handle.write("001\t3\tGH13\n")
        with self.assertRaises(ValueError):
            dbcan.parse_outputs(self.native, ["001"])

    def test_numeric_validation(self):
        path = self.native / "dbCAN_hmm_results.tsv"
        text = path.read_text()
        for old, bad in [("0.8", "nan"), ("0.8", "1.5"), ("1e-30", "-1"), ("\t100\t", "\t0\t")]:
            with self.subTest(bad=bad):
                path.write_text(text.replace(old, bad))
                with self.assertRaises(ValueError):
                    dbcan.parse_outputs(self.native, ["001"])

    def test_integrate_preserves_ko_decisions_and_evidence(self):
        kofam = self.root / "kofam.tsv"
        kofam.write_text("gene_id\tko\tassignment\tbit_score\te_value\tthreshold\tscore_type\n"
                         "001\tK00001\trescued\t80\t1e-7\t100\tfull\n")
        baseline = integrate_annotations(protein_fasta=self.fasta, kofam_tsv=kofam)
        enriched = integrate_annotations(protein_fasta=self.fasta, kofam_tsv=kofam, dbcan_tsv=self.summary())
        assert_frame_equal(baseline.summary, enriched.summary.select(baseline.summary.columns))
        assert_frame_equal(baseline.evidence, enriched.evidence)
        self.assertEqual(enriched.summary.row(0, named=True)["gene_id"], "001")
        self.assertEqual(enriched.summary.row(0, named=True)["dbcan_id"], "GH13;GH5")

    def test_dbcan_only_and_union_inventory(self):
        table = self.summary()
        result = integrate_annotations(dbcan_tsv=table)
        self.assertEqual(result.summary["gene_id"].to_list(), ["001", "empty"])
        self.assertEqual(set(result.summary["accepted_ko"]), {"-"})
        self.assertEqual(set(result.summary["consensus_level"]), {"unannotated"})
        self.assertTrue(result.evidence.is_empty())
        fasta = self.root / "other.faa"
        fasta.write_text(">other\nAAAA\n")
        with self.assertRaises(ValueError):
            integrate_annotations(protein_fasta=fasta, dbcan_tsv=table)
        kofam = self.root / "kofam.tsv"
        kofam.write_text("gene_id\tko\tassignment\tbit_score\te_value\tthreshold\tscore_type\n"
                         "other\tK00001\tthreshold\t110\t1e-20\t100\tfull\n")
        result = integrate_annotations(kofam_tsv=kofam, dbcan_tsv=table)
        self.assertEqual(result.summary["gene_id"].to_list(), ["other", "001", "empty"])
        self.assertEqual(result.summary.row(0, named=True)["dbcan_tools_count"], "0")

    def test_duplicate_summary_rejected(self):
        table = self.summary()
        with open(table, "a") as handle:
            handle.write(table.read_text().splitlines()[1] + "\n")
        with self.assertRaises(ValueError):
            integrate_annotations(dbcan_tsv=table)

    def test_annotate_command_and_provenance(self):
        output = self.root / "out" / "dbcan_annotations.tsv"
        calls = []

        def recording_run(command, log):
            calls.append(command)
            fake_run(command, log)

        with patch.object(dbcan, "validate_database"), patch.object(dbcan, "tool_version", return_value="5.2.9"), \
                patch.object(dbcan, "sha256", return_value="checksum"), patch.object(dbcan, "_run", side_effect=recording_run), \
                patch.object(dbcan, "run_command", return_value=subprocess.CompletedProcess([], 0, "diamond 2.2.6\n")):
            dbcan.annotate(argparse.Namespace(protein_fasta=self.fasta, database_dir=self.root, threads="4", dbcan_keep_raw=True), output)
            note = output.parent / "dbcan" / "user-notes.txt"
            note.write_text("preserve me")
            dbcan.annotate(argparse.Namespace(protein_fasta=self.fasta, database_dir=self.root, threads="4", dbcan_keep_raw=True), output)
            self.assertEqual(note.read_text(), "preserve me")
        command = calls[0]
        self.assertEqual(command[command.index("--threads") + 1], "4")
        self.assertEqual(command[command.index("--mode") + 1], "protein")
        self.assertEqual(command[command.index("--methods") + 1], "diamond,hmm,dbCANsub")
        self.assertTrue((output.parent / "dbcan" / "overview.tsv").exists())
        self.assertEqual(len(dbcan.read_summary(output)), 2)
        metadata = json.loads((output.parent / "dbcan_metadata.json").read_text())
        self.assertEqual(metadata["protein_fasta"]["sha256"], "checksum")

    def test_default_outputs_are_compact(self):
        output = self.root / "out" / "dbcan_overview.tsv"
        with patch.object(dbcan, "validate_database"), patch.object(dbcan, "tool_version", return_value=dbcan.VERSION), \
                patch.object(dbcan, "_run", side_effect=fake_run):
            dbcan.annotate(argparse.Namespace(protein_fasta=self.fasta, database_dir=self.root, threads=1), output)
        self.assertEqual(sorted(p.name for p in output.parent.iterdir()),
                         [".dbcan_evidence.tsv", "dbcan_overview.tsv"])
        self.assertEqual(len(dbcan.read_evidence(output.parent / ".dbcan_evidence.tsv", ["001", "empty"])), 5)

    def test_domain_evidence_merges_without_changing_ko_calls(self):
        summary = self.summary()
        _, records = dbcan.parse_outputs(self.native, ["001", "empty"])
        evidence = self.root / "domains.tsv"
        dbcan.write_table(evidence, dbcan.EVIDENCE_COLUMNS, records)
        kofam = self.root / "kofam.tsv"
        kofam.write_text("gene_id\tko\tassignment\n001\tK00001\tthreshold\n")
        baseline = integrate_annotations(protein_fasta=self.fasta, kofam_tsv=kofam)
        result = integrate_annotations(protein_fasta=self.fasta, kofam_tsv=kofam, dbcan_tsv=summary,
                                       dbcan_evidence_tsv=evidence, output_tsv=self.root / "combined.tsv")
        assert_frame_equal(baseline.summary, result.summary.select(baseline.summary.columns))
        audit = result.evidence
        ko = audit.filter(pl.col("method") != "dbcan").select(baseline.evidence.columns)
        assert_frame_equal(baseline.evidence, ko)
        domains = audit.filter(pl.col("method") == "dbcan")
        self.assertEqual(domains.height, 5)
        self.assertEqual(set(domains["ko"]), {"-"})
        self.assertEqual(set(domains["cross_method_status"]), {"supplementary"})
        self.assertEqual(set(domains["dbcan_source_row"]), {row["source_row"] for row in records})
        self.assertEqual(set(domains["dbcan_feature_type"]), {"cazy_family", "cazy_subfamily", "cazy_alignment"})
        extra_columns = set(audit.columns) - set(baseline.evidence.columns)
        self.assertEqual(extra_columns, {
            "dbcan_feature_type", "dbcan_feature_id", "dbcan_query_start", "dbcan_query_end",
            "dbcan_coverage", "dbcan_ec", "dbcan_substrate", "dbcan_method", "dbcan_source_row",
        })
        ko_rows = audit.filter(pl.col("method") != "dbcan").select(sorted(extra_columns))
        self.assertTrue(all((ko_rows[column] == "-").all() for column in ko_rows.columns))
        roundtrip = integrate_annotations(protein_fasta=self.fasta, kofam_tsv=kofam, dbcan_tsv=summary,
                                          dbcan_evidence_tsv=self.root / "kolach_evidence.tsv")
        assert_frame_equal(result.summary, roundtrip.summary)
        assert_frame_equal(audit, roundtrip.evidence)
        # Previously exported combined tables remain readable after the rename.
        legacy = audit.rename({column: column.removeprefix("dbcan_") for column in extra_columns
                               if column != "dbcan_method"})
        legacy_path = self.root / "legacy_evidence.tsv"
        legacy.write_csv(legacy_path, separator="\t")
        legacy_result = integrate_annotations(protein_fasta=self.fasta, kofam_tsv=kofam, dbcan_tsv=summary,
                                              dbcan_evidence_tsv=legacy_path)
        assert_frame_equal(audit, legacy_result.evidence)
        with self.assertRaisesRegex(ValueError, "overview"):
            integrate_annotations(dbcan_evidence_tsv=evidence)
        for column, value in [("gene_id", "unknown"), ("method", "unknown"), ("query_start", "0")]:
            bad = [dict(row) for row in records]
            bad[0][column] = value
            dbcan.write_table(evidence, dbcan.EVIDENCE_COLUMNS, bad)
            with self.subTest(column=column), self.assertRaises(ValueError):
                integrate_annotations(dbcan_tsv=summary, dbcan_evidence_tsv=evidence)

    def test_empty_domain_evidence_keeps_all_unannotated_genes(self):
        native_fixture(self.native, empty=True)
        evidence = self.root / "domains.tsv"
        dbcan.write_table(evidence, dbcan.EVIDENCE_COLUMNS, [])
        result = integrate_annotations(protein_fasta=self.fasta, dbcan_tsv=self.summary(),
                                       dbcan_evidence_tsv=evidence, output_tsv=self.root / "combined.tsv")
        self.assertEqual(result.summary["gene_id"].to_list(), ["001", "empty"])
        self.assertTrue(result.evidence.is_empty())
        self.assertEqual(set(result.summary["dbcan_tools_count"]), {"0"})
        self.assertIn("dbcan_feature_id", (self.root / "kolach_evidence.tsv").read_text().splitlines()[0])
        self.assertEqual(dbcan.read_evidence(self.root / "kolach_evidence.tsv", ["001", "empty"]), [])

    @unittest.skipUnless(symlinks_supported(), "symlinks unavailable")
    def test_output_collision_guards_preserve_inputs(self):
        database = self.root / "dbcan"
        database.mkdir()
        for name in dbcan.ASSETS:
            (database / name).write_text("original database")
        cases = [self.root / "dbcan_annotations.tsv"]
        nested = database / "nested"
        nested.mkdir()
        cases.append(nested / "dbcan_annotations.tsv")
        for output in cases:
            with self.subTest(output=output), patch.object(dbcan, "validate_database") as validation:
                with self.assertRaisesRegex(ValueError, "overlap"):
                    dbcan.annotate(argparse.Namespace(protein_fasta=self.fasta, database_dir=self.root, threads=1), output)
                validation.assert_not_called()
        self.assertTrue(all((database / name).read_text() == "original database" for name in dbcan.ASSETS))
        out = self.root / "results"
        native = out / "dbcan"
        native.mkdir(parents=True)
        note = native / "keep.txt"
        note.write_text("user data")
        with self.assertRaisesRegex(ValueError, "nonempty"):
            dbcan.annotate(argparse.Namespace(protein_fasta=self.fasta, database_dir=self.root, threads=1), out / "dbcan_annotations.tsv")
        self.assertEqual(note.read_text(), "user data")
        other = self.root / "other"
        other.mkdir()
        (other / "dbcan").symlink_to(database, target_is_directory=True)
        with self.assertRaisesRegex(ValueError, "symlink"):
            dbcan.annotate(argparse.Namespace(protein_fasta=self.fasta, database_dir=self.root, threads=1), other / "dbcan_annotations.tsv")
        # Guard input FASTAs even in a directory previously created by Kolach.
        (native / dbcan.OWNER_FILE).write_text(dbcan.OWNER_TEXT)
        fasta = native / "input.faa"
        fasta.write_text(">original\nAAAA\n")
        with self.assertRaisesRegex(ValueError, "input FASTA"):
            dbcan.annotate(argparse.Namespace(protein_fasta=fasta, database_dir=self.root, threads=1), out / "dbcan_annotations.tsv")
        self.assertEqual(fasta.read_text(), ">original\nAAAA\n")

    @unittest.skipUnless(symlinks_supported(), "symlinks unavailable")
    def test_sidecar_symlinks_and_hardlinks_cannot_overwrite_sources(self):
        database = self.root / "dbcan"
        database.mkdir()
        asset = database / "CAZy.dmnd"
        asset.write_text("original database")
        out = self.root / "results"
        out.mkdir()
        for filename in ("dbcan_evidence.tsv", ".dbcan_evidence.tsv", "dbcan_metadata.json"):
            for hardlink in (False, True):
                with self.subTest(filename=filename, hardlink=hardlink):
                    link = out / filename
                    if hardlink:
                        os.link(asset, link)
                    else:
                        link.symlink_to(asset)
                    with self.assertRaisesRegex(ValueError, "alias"):
                        dbcan.annotate(argparse.Namespace(protein_fasta=self.fasta, database_dir=self.root, threads=1),
                                       out / "dbcan_annotations.tsv")
                    self.assertEqual(asset.read_text(), "original database")
                    link.unlink()

    def test_download_marker_only_after_validation(self):
        directory = self.root / "db"
        payload = "fixture"

        def fake_download(url, destination):
            self.assertEqual(url, f"{dbcan.BASE_URL}/{dbcan.ASSETS[destination.name]}")
            destination.write_text(payload)
            return dbcan.sha256(destination)

        with patch.object(dbcan, "download_atomic", side_effect=fake_download), \
                patch.object(dbcan, "validate_database"):
            dbcan.download_dbcan(directory)
        self.assertTrue((directory / ".download_complete").exists())
        manifest_text = (directory / "manifest.json").read_text()
        manifest = json.loads(manifest_text)
        self.assertEqual(manifest["release"], dbcan.RELEASE)
        self.assertEqual(manifest["compatible_tool_version"], dbcan.VERSION)
        for name in dbcan.ASSETS:
            self.assertEqual(manifest["files"][name]["sha256"], dbcan.sha256(directory / name))
        payload = "invalid replacement"
        with patch.object(dbcan, "download_atomic", side_effect=fake_download), \
                patch.object(dbcan, "validate_database", side_effect=ValueError("broken")):
            with self.assertRaises(ValueError):
                dbcan.download_dbcan(directory)
        self.assertFalse((directory / ".download_complete").exists())
        self.assertEqual((directory / "manifest.json").read_text(), manifest_text)
        self.assertTrue(all((directory / name).read_text() == "fixture" for name in dbcan.ASSETS))

    def test_interrupted_download_preserves_existing_bundle(self):
        from io import BytesIO
        from urllib.error import URLError

        directory = self.root / "db"
        directory.mkdir()
        for name in [*dbcan.ASSETS, "manifest.json", ".download_complete"]:
            (directory / name).write_text("previous")
        calls = 0

        def fake_urlopen(*args, **kwargs):
            nonlocal calls
            calls += 1
            if calls == 1:
                return BytesIO(b"new asset")
            raise URLError("interrupted")

        with patch("kolach.utils.download.urlopen", side_effect=fake_urlopen), \
                patch("kolach.utils.download.time.sleep"), \
                patch.object(dbcan, "validate_database") as validate:
            with self.assertRaises(URLError):
                dbcan.download_dbcan(directory)
        validate.assert_not_called()
        self.assertFalse((directory / ".download_complete").exists())
        self.assertTrue(all((directory / name).read_text() == "previous"
                            for name in [*dbcan.ASSETS, "manifest.json"]))
        self.assertEqual(sorted(p.name for p in directory.iterdir()), sorted([*dbcan.ASSETS, "manifest.json"]))

    def test_database_and_process_failures(self):
        with self.assertRaises(FileNotFoundError):
            dbcan.validate_database(self.root)
        with self.assertRaises(subprocess.CalledProcessError):
            dbcan._run([sys.executable, "-c", "raise SystemExit(1)"], self.root / "failed.log")
        with self.assertRaises(RuntimeError):
            dbcan._run([sys.executable, "-c", "print('ERROR: caught upstream error')"], self.root / "caught.log")
        with patch.object(dbcan, "run_command", return_value=subprocess.CompletedProcess([], 0, "dbCAN version: 4.0\n")):
            with self.assertRaises(RuntimeError):
                dbcan.tool_version()

    def test_unmapped_search_ids_are_rejected(self):
        mapping = dbcan.prepare_input(self.fasta, self.native, ["001", "empty"])
        # Outputs still carry the original ID, as if the renaming were skipped.
        with self.assertRaisesRegex(ValueError, "unknown gene ID"):
            dbcan.parse_outputs(self.native, ["001", "empty"], mapping)

    def test_fasta_structure_errors(self):
        for text in [">\nAAAA\n>001\nAAAA\n", "AAAA\n>001\nAAAA\n"]:
            with self.subTest(text=text):
                fasta = self.root / "bad.faa"
                fasta.write_text(text)
                with self.assertRaises(ValueError):
                    dbcan.prepare_input(fasta, self.native, ["001"])

    def test_preliminary_ec_and_decimal_coordinates(self):
        path = self.native / "dbCANsub_hmm_results.tsv"
        path.write_text(path.read_text().replace("3.2.1.4:3", "2.4.1.n2:3").replace("\t110\t", "\t110.0\t"))
        rows, evidence = dbcan.parse_outputs(self.native, ["001", "empty"])
        self.assertIn("GH5;EC:2.4.1.n2", rows[0]["dbcan_family_ec"])
        self.assertEqual(len(evidence), 5)

    def test_diamond_keeps_non_family_labels(self):
        path = self.native / "diamond.out"
        path.write_text(path.read_text().replace("AA12345.1|GH13|CBM20", "AA12345.1|GH13|cohesin|3.2.1.1"))
        rows, _ = dbcan.parse_outputs(self.native, ["001", "empty"])
        self.assertEqual(rows[0]["dbcan_cazy_id"], "GH13;cohesin")

    def test_rerun_removes_stale_raw_outputs(self):
        output = self.root / "out" / "dbcan_overview.tsv"
        args = argparse.Namespace(protein_fasta=self.fasta, database_dir=self.root, threads=1, dbcan_keep_raw=True)
        with patch.object(dbcan, "validate_database"), patch.object(dbcan, "tool_version", return_value=dbcan.VERSION), \
                patch.object(dbcan, "sha256", return_value="checksum"), patch.object(dbcan, "_run", side_effect=fake_run), \
                patch.object(dbcan, "run_command", return_value=subprocess.CompletedProcess([], 0, "diamond 2.2.6\n")):
            dbcan.annotate(args, output)
            note = output.parent / "dbcan" / "user-notes.txt"
            note.write_text("preserve me")
            args.dbcan_keep_raw = False
            dbcan.annotate(args, output)
            # The old search-ID map and sidecars no longer describe this run.
            self.assertEqual(sorted(p.name for p in (output.parent / "dbcan").iterdir()),
                             [dbcan.OWNER_FILE, "user-notes.txt"])
            self.assertFalse((output.parent / "dbcan_evidence.tsv").exists())
            self.assertFalse((output.parent / "dbcan_metadata.json").exists())
            # Once the marker lists no files, a user file named like a generated
            # one is no longer Kolach's to remove.
            user_input = output.parent / "dbcan" / "input.faa"
            user_input.write_text("user-added file")
            dbcan.annotate(args, output)
            self.assertEqual(user_input.read_text(), "user-added file")
            note.unlink()
            user_input.unlink()
            dbcan.annotate(args, output)
            self.assertFalse((output.parent / "dbcan").exists())

    def test_partial_overview_and_mismatched_evidence_rejected(self):
        summary = self.summary()
        fasta = self.root / "more.faa"
        fasta.write_text(self.fasta.read_text() + ">extra\nAAAA\n")
        with self.assertRaisesRegex(ValueError, "covers 2 of 3"):
            integrate_annotations(protein_fasta=fasta, dbcan_tsv=summary)
        _, records = dbcan.parse_outputs(self.native, ["001", "empty"])
        evidence = self.root / "domains.tsv"
        dbcan.write_table(evidence, dbcan.EVIDENCE_COLUMNS, [r for r in records if r["method"] != "diamond"])
        with self.assertRaisesRegex(ValueError, "disagree"):
            integrate_annotations(protein_fasta=self.fasta, dbcan_tsv=summary, dbcan_evidence_tsv=evidence)
        rows = dbcan.read_summary(summary)
        rows[0]["dbcan_tools_count"] = "2"
        dbcan.write_table(summary, ["gene_id", *dbcan.SUMMARY_COLUMNS], rows)
        with self.assertRaisesRegex(ValueError, "tool count"):
            dbcan.read_summary(summary)

    def test_cli_forwarding(self):
        from kolach.cli import main
        for command in ["download", "annotate"]:
            argv = ["kolach", command, "--databases", "dbcan", "--database-dir", str(self.root)]
            if command == "annotate":
                # Keep the run manifest out of the cwd's default ./kolach_output.
                argv += ["--protein-fasta", str(self.fasta), "--output-dir", str(self.root / "annotate_out")]
            with patch.object(sys, "argv", argv), patch("kolach.cli.run_workflow") as run, \
                    patch.object(dbcan, "check_dependencies"):
                run.return_value = 0
                main()
                self.assertEqual(run.call_args.args[0], f"{command}.smk")
                self.assertEqual(run.call_args.args[1]["databases"], ["dbcan"])
        output = self.root / "integrated.tsv"
        argv = ["kolach", "integrate", "--dbcan-table", str(self.summary()), "--output-file", str(output)]
        with patch.object(sys, "argv", argv):
            main()
        self.assertIn("dbcan_id", output.read_text().splitlines()[0])

    def test_cli_preflight_reports_missing_dbcan_executable(self):
        from kolach.cli import main
        import contextlib
        import io

        for missing in ("run_dbcan", "hmmstat", "diamond"):
            with self.subTest(missing=missing), \
                    patch.object(dbcan.shutil, "which", side_effect=lambda name: None if name == missing else f"/bin/{name}"), \
                    patch("kolach.cli.run_workflow") as run, \
                    contextlib.redirect_stderr(io.StringIO()) as error, \
                    self.assertRaises(SystemExit) as exit_:
                main(["annotate", "--databases", "dbcan", "--database-dir", str(self.root),
                      "--protein-fasta", str(self.fasta)])
            self.assertEqual(exit_.exception.code, 1)
            self.assertIn(missing, error.getvalue())
            run.assert_not_called()


@unittest.skipUnless(shutil.which("snakemake"), "Snakemake is optional")
class TestDbcanWorkflow(unittest.TestCase):
    """Run the real DAG with deterministic stand-ins for search executables."""

    setUp = TestDbcan.setUp
    def test_workflow_reruns_and_pathway(self):
        root = Path(__file__).resolve().parents[1]
        bindir = self.root / "bin"
        bindir.mkdir()
        script = """#!/usr/bin/env python3
import csv, os, re, sys, pathlib
if pathlib.Path(sys.argv[0]).name != 'run_dbcan':
    raise SystemExit(0)
if sys.argv[1] == 'version':
    print('dbCAN version: 5.2.9')
else:
    out = pathlib.Path(sys.argv[sys.argv.index('--output_dir')+1])
    out.mkdir(parents=True, exist_ok=True)
    with open(out / 'gene_ids.tsv') as handle:
        search = {r['gene_id']: r['search_id'] for r in csv.DictReader(handle, delimiter='\\t')}
    for source in pathlib.Path(os.environ['DBCAN_FIXTURE']).glob('*'):
        text = re.sub(r'(?<![\\w.])001(?![\\w.])', search['001'], source.read_text())
        (out / source.name).write_text(text)
"""
        for name in ["run_dbcan", "hmmstat", "hmmsearch", "diamond"]:
            path = bindir / name
            path.write_text(script)
            path.chmod(0o755)
        database = self.root / "database"
        db = database / "dbcan"
        db.mkdir(parents=True)
        for name in dbcan.ASSETS:
            (db / name).write_text("fixture")
        (db / "fam-substrate-mapping.tsv").write_text(
            "Family\tSubstrate_curated\tEC_Number\nGH13\tstarch\t3.2.1.1\n")
        (database / "ko00001.json").write_text(json.dumps({"name": "root", "children": []}))
        out = self.root / "results"
        env = {**os.environ, "PATH": f"{bindir}:{os.environ['PATH']}",
               "DBCAN_FIXTURE": str(self.native), "PYTHONPATH": str(root / "src"),
               "XDG_CACHE_HOME": str(self.root / "cache")}
        cmd = [sys.executable, "-m", "kolach.cli", "--debug", "annotate", "--databases", "dbcan",
               "--protein-fasta", str(self.fasta), "--database-dir", str(database),
               "--output-dir", str(out), "--add-pathways"]
        # cli.py is an executable module; Snakemake uses the same isolated cwd.
        result = subprocess.run(cmd, env=env, cwd=self.root, capture_output=True, text=True)
        self.assertEqual(result.returncode, 0, result.stdout + result.stderr)
        self.assertIn("DEBUG kolach.utils.exec: Running command: run_dbcan CAZyme_annotation", result.stderr)
        summary = out / "annotations/kolach_annotations.tsv"
        evidence = out / "annotations/kolach_evidence.tsv"
        self.assertTrue(summary.exists())
        self.assertIn("dbcan_id", summary.read_text().splitlines()[0])
        self.assertEqual({path.relative_to(out).as_posix() for path in out.rglob("*") if path.is_file()},
                         {"annotations/kolach_annotations.tsv", "annotations/kolach_evidence.tsv",
                          "annotations/kolach_genome_summary.tsv", "kolach_run.json"})
        manifest = json.loads((out / "kolach_run.json").read_text())
        self.assertEqual(manifest["databases"]["dbcan"]["download_manifest"],
                         json.loads((database / "dbcan" / "manifest.json").read_text())
                         if (database / "dbcan" / "manifest.json").is_file() else None)
        self.assertEqual(set(manifest["outputs"]), {summary.relative_to(out).as_posix(),
                                                   evidence.relative_to(out).as_posix(),
                                                   "annotations/kolach_genome_summary.tsv"})
        with open(evidence) as handle:
            audit = list(csv.DictReader(handle, delimiter="\t"))
        self.assertEqual(len(audit), 5)
        self.assertEqual({row["method"] for row in audit}, {"dbcan"})
        timestamp = summary.stat().st_mtime_ns
        result = subprocess.run(cmd, env=env, cwd=self.root, capture_output=True, text=True)
        self.assertEqual(result.returncode, 0, result.stdout + result.stderr)
        self.assertEqual(summary.stat().st_mtime_ns, timestamp)
        evidence.unlink()
        result = subprocess.run(cmd, env=env, cwd=self.root, capture_output=True, text=True)
        self.assertEqual(result.returncode, 0, result.stdout + result.stderr)
        with open(evidence) as handle:
            self.assertEqual(len(list(csv.DictReader(handle, delimiter="\t"))), 5)
        self.assertFalse((out / "tools/dbcan/.dbcan_evidence.tsv").exists())
        self.assertFalse((out / "tools/dbcan/dbcan").exists())
        (db / "dbCAN.hmm").write_text("changed fixture")
        result = subprocess.run(cmd, env=env, cwd=self.root, capture_output=True, text=True)
        self.assertEqual(result.returncode, 0, result.stdout + result.stderr)
        self.assertGreater(summary.stat().st_mtime_ns, timestamp)
        # Add a captured KOfam table; exercise the mixed-tool integration DAG
        # without running another annotation search.
        kofam_db = database / "kofam"
        kofam_db.mkdir()
        (kofam_db / "profiles.hmm").write_text("fixture")
        (kofam_db / "ko_list").write_text("knum\tdefinition\nK00001\tExample\n")
        (out / "tools/kofam").mkdir(parents=True, exist_ok=True)
        (out / "tools/kofam/annotations.tsv").write_text(
            "gene_id\tko\tassignment\tbit_score\te_value\tthreshold\tscore_type\n"
            "001\tK00001\tthreshold\t110\t1e-20\t100\tfull\n")
        mixed = cmd.copy()
        mixed.insert(mixed.index("dbcan"), "kofam")
        mixed.append("--keep-tool-outputs")
        result = subprocess.run(mixed, env=env, cwd=self.root, capture_output=True, text=True)
        self.assertEqual(result.returncode, 0, result.stdout + result.stderr)
        with open(summary) as handle:
            rows = list(csv.DictReader(handle, delimiter="\t"))
        self.assertEqual(rows[0]["accepted_ko"], "K00001")
        self.assertEqual(rows[0]["dbcan_id"], "GH13;GH5")
        # Raw output is retained only when requested, and missing raw files repair.
        mixed.append("--dbcan-keep-raw")
        result = subprocess.run(mixed, env=env, cwd=self.root, capture_output=True, text=True)
        self.assertEqual(result.returncode, 0, result.stdout + result.stderr)
        # Every advertised deliverable must be repaired when removed, even
        # when the summary consumed by integration is still present.
        repair = [out / "tools/dbcan" / name for name in
                  ("dbcan_evidence.tsv", "dbcan_metadata.json", "dbcan/overview.tsv")]
        for path in repair:
            path.unlink()
        result = subprocess.run(mixed, env=env, cwd=self.root, capture_output=True, text=True)
        self.assertEqual(result.returncode, 0, result.stdout + result.stderr)
        self.assertTrue(all(path.exists() for path in repair))
        # A success marker does not hide a missing asset at DAG-build time.
        (db / ".download_complete").touch()
        (db / "dbCAN.hmm").unlink()
        fresh = cmd.copy()
        fresh[fresh.index("--output-dir") + 1] = str(self.root / "fresh")
        result = subprocess.run(fresh, env=env, cwd=self.root, capture_output=True, text=True)
        self.assertNotEqual(result.returncode, 0)
        self.assertIn("MissingInputException", result.stdout + result.stderr)


if __name__ == "__main__":
    unittest.main()
