"""Tests for kolach.run.check (`kolach check`)."""
import contextlib
import io
import json
from pathlib import Path
import tempfile
import unittest
from unittest import mock

from kolach import cli
from kolach.run import check
from kolach.run.manifest import database_records


class TestCheckTools(unittest.TestCase):
    def test_check_tools_reports_expected_entries(self):
        tools = check.check_tools()
        names = [item["name"] for item in tools]
        for expected in (
            "python", "snakemake", "polars", "pyhmmer", "hmmer", "emapper.py",
            "diamond", "mmseqs", "deepkoala", "torch", "dbcan", "graftM", "pplacer", "pyrodigal",
        ):
            self.assertIn(expected, names)

    def test_check_pyrodigal_missing_warns(self):
        with mock.patch("kolach.methods.prodigal.check_dependencies", side_effect=ImportError("no pyrodigal")):
            item = check._check_pyrodigal()
        self.assertEqual(item["status"], "warn")
        self.assertIn("no pyrodigal", item["detail"])

    def test_check_torch_cpu_vs_cuda_vs_missing(self):
        with mock.patch.object(check, "_package_version", return_value=None):
            item = check._check_torch()
            self.assertEqual(item["status"], "warn")
            self.assertFalse(item["cuda_available"])

        fake_torch = mock.Mock()
        fake_torch.cuda.is_available.return_value = True
        fake_torch.cuda.device_count.return_value = 1
        fake_torch.cuda.get_device_name.return_value = "NVIDIA A100"
        with mock.patch.object(check, "_package_version", return_value="2.5.0"), \
                mock.patch.dict("sys.modules", {"torch": fake_torch}):
            item = check._check_torch()
            self.assertEqual(item["status"], "ok")
            self.assertTrue(item["cuda_available"])
            self.assertEqual(item["devices"], ["NVIDIA A100"])
            self.assertIn("NVIDIA A100", item["detail"])

        fake_torch.cuda.is_available.return_value = False
        with mock.patch.object(check, "_package_version", return_value="2.5.0"), \
                mock.patch.dict("sys.modules", {"torch": fake_torch}):
            item = check._check_torch()
            self.assertEqual(item["status"], "ok")
            self.assertFalse(item["cuda_available"])
            self.assertIn("CPU only", item["detail"])


class TestCheckDatabases(unittest.TestCase):
    def test_missing_database_dir_fails(self):
        with tempfile.TemporaryDirectory() as tmp:
            items = check.check_databases(Path(tmp) / "does_not_exist")
        self.assertEqual(len(items), 1)
        self.assertEqual(items[0]["status"], "fail")

    def test_empty_database_dir_warns_for_all_databases(self):
        with tempfile.TemporaryDirectory() as tmp:
            items = check.check_databases(tmp)
        by_name = {item["name"]: item for item in items}
        for name in ("kofam", "eggnog", "deepkoala", "dbcan", "graftm",
                     "ko00001.json", "kegg_modules.json", "kegg_maps.json"):
            self.assertEqual(by_name[name]["status"], "warn", name)

    def test_complete_and_corrupt_databases(self):
        from kolach.methods.dbcan import ASSETS
        from tests.test_kegg_modules import module_record, write_fixture_cache

        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            (root / "kofam").mkdir()
            (root / "kofam" / "profiles.hmm").touch()
            (root / "kofam" / "ko_list").touch()
            (root / "eggnog").mkdir()
            (root / "eggnog" / ".download_complete").touch()
            for name in ("eggnog.db", "eggnog.taxa.db", "eggnog_proteins.dmnd"):
                (root / "eggnog" / name).write_text("fixture")
            (root / "deepkoala" / "202608").mkdir(parents=True)
            (root / "deepkoala" / "202608" / "manifest.json").write_text("{}")
            (root / "dbcan").mkdir()
            for asset in ASSETS:
                (root / "dbcan" / asset).touch()
            (root / "graftm").mkdir()
            (root / "graftm" / ".download_complete").touch()
            (root / "graftm" / "manifest.json").write_text("{}")
            (root / "ko00001.json").write_text(json.dumps({"name": "ko00001", "children": []}))
            write_fixture_cache(root, {"M00001": module_record("K00001")})
            (root / "kegg_maps.json").write_text(json.dumps({
                "version": 2, "source": "test", "maps": {"ko00010": {"entries": []}}, "compounds": {},
            }))

            items = check.check_databases(root)
            by_name = {item["name"]: item for item in items}
            for name, item in by_name.items():
                self.assertEqual(item["status"], "ok", f"{name}: {item}")

            # Corrupt / incomplete cases should fail.
            (root / "kofam" / "ko_list").unlink()
            (root / "deepkoala" / "202701").mkdir()
            (root / "dbcan" / next(iter(ASSETS))).unlink()
            (root / "graftm" / "manifest.json").unlink()
            (root / "ko00001.json").write_text("not json")
            (root / "kegg_modules.json").write_text("not json")
            (root / "kegg_maps.json").write_text("not json")

            items = check.check_databases(root)
            by_name = {item["name"]: item for item in items}
            for name in ("kofam", "dbcan", "graftm", "ko00001.json", "kegg_modules.json", "kegg_maps.json"):
                self.assertEqual(by_name[name]["status"], "fail", f"{name}: {by_name[name]}")
            # An interrupted newer DeepKOALA release only warns while an older one is complete.
            self.assertEqual(by_name["deepkoala"]["status"], "warn")
            self.assertEqual(by_name["deepkoala"]["release"], "202608")
            (root / "deepkoala" / "202608" / "manifest.json").unlink()
            by_name = {item["name"]: item for item in check.check_databases(root)}
            self.assertEqual(by_name["deepkoala"]["status"], "fail")

    def test_file_at_database_subdir_fails_without_crashing(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            for name in ("kofam", "eggnog", "deepkoala", "dbcan", "graftm"):
                (root / name).write_text("not a directory")
            items = check.check_databases(root)
            by_name = {item["name"]: item for item in items}
            for name in ("kofam", "eggnog", "deepkoala", "dbcan", "graftm"):
                self.assertEqual(by_name[name]["status"], "fail", f"{name}: {by_name[name]}")
                self.assertIn("expected directory", by_name[name]["detail"])

    def test_eggnog_checks_search_assets_for_each_mode(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            eggnog = root / "eggnog"
            eggnog.mkdir()
            (eggnog / ".download_complete").touch()

            def eggnog_check():
                result = next(item for item in check.check_databases(root) if item["name"] == "eggnog")
                for mode in ("diamond", "mmseqs"):
                    selected = cli.downloaded_databases(root, eggnog_mode=mode)
                    self.assertEqual("eggnog" in selected, result[mode])
                return result

            self.assertEqual(eggnog_check()["status"], "fail")
            (eggnog / "eggnog.db").write_text("fixture")
            (eggnog / "eggnog.taxa.db").write_text("fixture")
            (eggnog / "eggnog_proteins.dmnd").touch()
            (eggnog / "eggnog.db.mmseqs.index").write_text("partial index")
            self.assertEqual(eggnog_check()["status"], "fail")
            mmseqs_dir = eggnog / "mmseqs"
            mmseqs_dir.mkdir()
            for suffix in ("", ".index", ".dbtype", "_h", "_h.index", "_h.dbtype"):
                (mmseqs_dir / f"mmseqs.db{suffix}").write_text("fixture")
            result = eggnog_check()
            self.assertEqual(result["status"], "ok")
            self.assertTrue(result["mmseqs"])
            self.assertFalse(result["diamond"])
            (eggnog / "eggnog_proteins.dmnd").write_text("fixture")
            self.assertTrue(eggnog_check()["diamond"])


    def test_manifest_tracks_selected_mmseqs_prefix(self):
        with tempfile.TemporaryDirectory() as tmp:
            directory = Path(tmp) / "eggnog"
            (directory / "mmseqs").mkdir(parents=True)
            for prefix in ("eggnog.db.mmseqs", "mmseqs/mmseqs.db"):
                paths = [directory / f"{prefix}{suffix}" for suffix in
                         ("", ".index", ".dbtype", "_h", "_h.index", "_h.dbtype")]
                for path in paths:
                    path.write_text("fixture")
                records = database_records(dict(database_dir=tmp, databases=["eggnog"], eggnog_mode="mmseqs"))
                search = records["eggnog"]["search_db"]
                self.assertEqual({item["path"] for item in search.values()}, {str(p.resolve()) for p in paths})
                self.assertTrue(all("modified" in item and "sha256" not in item for item in search.values()))


class TestCheckSlurmAndCLI(unittest.TestCase):
    def test_bundled_slurm_profile_is_valid(self):
        items = check.check_slurm()
        by_name = {item["name"]: item for item in items}
        self.assertEqual(by_name["slurm_profile"]["status"], "ok")

    def test_invalid_slurm_profile_fails(self):
        with tempfile.TemporaryDirectory() as tmp:
            items = check.check_slurm(slurm_profile=tmp)
            by_name = {item["name"]: item for item in items}
            self.assertEqual(by_name["slurm_profile"]["status"], "fail")

            (Path(tmp) / "config.yaml").write_text("- not a mapping\n")
            items = check.check_slurm(slurm_profile=tmp)
            by_name = {item["name"]: item for item in items}
            self.assertEqual(by_name["slurm_profile"]["status"], "fail")

    def test_exit_codes_and_json_cli(self):
        ok_item = [{"name": "x", "status": "ok", "detail": "ok"}]
        warn_item = [{"name": "x", "status": "warn", "detail": "warn"}]
        fail_item = [{"name": "x", "status": "fail", "detail": "fail"}]

        with mock.patch.object(check, "check_tools", return_value=ok_item), \
                mock.patch.object(check, "check_slurm", return_value=ok_item), \
                contextlib.redirect_stdout(io.StringIO()) as out:
            cli.main(["check", "-J"])
        payload = json.loads(out.getvalue())
        self.assertEqual(payload["status"], "pass")
        self.assertEqual(payload["exit_code"], check.EXIT_PASS)

        with mock.patch.object(check, "check_tools", return_value=warn_item), \
                mock.patch.object(check, "check_slurm", return_value=ok_item), \
                contextlib.redirect_stdout(io.StringIO()) as out, \
                self.assertRaises(SystemExit) as exit_:
            cli.main(["check", "--json"])
        self.assertEqual(exit_.exception.code, check.EXIT_WARN)
        self.assertEqual(json.loads(out.getvalue())["status"], "warn")

        with mock.patch.object(check, "check_tools", return_value=fail_item), \
                mock.patch.object(check, "check_slurm", return_value=ok_item), \
                contextlib.redirect_stdout(io.StringIO()) as out, \
                self.assertRaises(SystemExit) as exit_:
            cli.main(["check"])
        self.assertEqual(exit_.exception.code, check.EXIT_FAIL)
        self.assertIn("Overall status: FAIL", out.getvalue())


if __name__ == "__main__":
    unittest.main()
