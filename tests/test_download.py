"""Unit tests for kolach.utils.download retry/backoff and kofam.download_kofam."""
import gzip
import hashlib
import io
import json
import os
from pathlib import Path
import socket
import ssl
import stat
import subprocess
import sys
import tarfile
import tempfile
import unittest
from unittest import mock
from urllib.error import HTTPError, URLError

from kolach.methods import kofam
from kolach.utils import download

SRC = Path(__file__).resolve().parents[1] / "src"
DOWNLOAD_SMK = SRC / "kolach" / "workflows" / "download.smk"


def _http_error(code: int, headers: dict | None = None) -> HTTPError:
    return HTTPError("https://example.invalid/x", code, f"HTTP {code}", headers or {}, None)


class TestDownloadRetry(unittest.TestCase):
    def setUp(self):
        self.tmp = tempfile.TemporaryDirectory()
        self.root = Path(self.tmp.name)

    def tearDown(self):
        self.tmp.cleanup()

    def test_retries_transient_http_and_network_errors_with_exponential_backoff(self):
        dest = self.root / "file.bin"
        sleeps = []
        side_effects = [
            _http_error(429),
            _http_error(503),
            URLError(socket.gaierror(socket.EAI_AGAIN, "temporary dns failure")),
            io.BytesIO(b"hello world"),
        ]
        with mock.patch.object(download, "urlopen", side_effect=side_effects) as fake_open, \
                mock.patch.object(download.time, "sleep", side_effect=sleeps.append):
            digest = download.download_atomic("https://example.invalid/x", dest, retries=3, backoff=0.5)

        self.assertEqual(dest.read_bytes(), b"hello world")
        self.assertEqual(digest, hashlib.sha256(b"hello world").hexdigest())
        self.assertEqual(fake_open.call_count, 4)
        self.assertEqual(sleeps, [0.5, 1.0, 2.0])
        self.assertEqual([p.name for p in self.root.iterdir()], ["file.bin"])

    def test_retries_timeout_and_500_502_504(self):
        for exc in (TimeoutError("timed out"), _http_error(500), _http_error(502), _http_error(504)):
            with self.subTest(exc=exc):
                dest = self.root / "target.bin"
                with mock.patch.object(download, "urlopen", side_effect=[exc, io.BytesIO(b"ok")]), \
                        mock.patch.object(download.time, "sleep") as fake_sleep:
                    download.download_atomic("https://example.invalid/x", dest, retries=1, backoff=0.1)
                self.assertEqual(dest.read_bytes(), b"ok")
                fake_sleep.assert_called_once_with(0.1)

    def test_honors_numeric_retry_after_header(self):
        dest = self.root / "retry_after.bin"
        sleeps = []
        with mock.patch.object(
            download,
            "urlopen",
            side_effect=[_http_error(429, {"Retry-After": "7"}), io.BytesIO(b"ok")],
        ), mock.patch.object(download.time, "sleep", side_effect=sleeps.append):
            download.download_atomic("https://example.invalid/x", dest, retries=1, backoff=1.0)
        self.assertEqual(sleeps, [7.0])

    def test_does_not_retry_permanent_url_errors(self):
        dest = self.root / "permanent.bin"
        for reason in (ssl.SSLError("certificate verify failed"),
                       socket.gaierror(socket.EAI_NONAME, "unknown host"), "bad url"):
            with self.subTest(reason=reason):
                with mock.patch.object(download, "urlopen", side_effect=URLError(reason)) as fake_open, \
                        mock.patch.object(download.time, "sleep") as fake_sleep:
                    with self.assertRaises(URLError):
                        download.download_atomic("https://example.invalid/x", dest, retries=3)
                self.assertEqual(fake_open.call_count, 1)
                fake_sleep.assert_not_called()

    def test_does_not_retry_non_transient_http_errors_or_validation_errors(self):
        dest = self.root / "not_found.bin"
        with mock.patch.object(download, "urlopen", side_effect=_http_error(404)) as fake_open, \
                mock.patch.object(download.time, "sleep") as fake_sleep:
            with self.assertRaises(HTTPError):
                download.download_atomic("https://example.invalid/x", dest, retries=3, backoff=1.0)
        self.assertEqual(fake_open.call_count, 1)
        fake_sleep.assert_not_called()
        self.assertFalse(dest.exists())

        def bad_validate(_path):
            raise ValueError("corrupt payload")

        with mock.patch.object(download, "urlopen", return_value=io.BytesIO(b"bad")) as fake_open, \
                mock.patch.object(download.time, "sleep") as fake_sleep:
            with self.assertRaisesRegex(ValueError, "corrupt payload"):
                download.download_atomic("https://example.invalid/x", dest, validate=bad_validate, retries=3)
        self.assertEqual(fake_open.call_count, 1)
        fake_sleep.assert_not_called()
        self.assertEqual(list(self.root.iterdir()), [])

    def test_partial_stream_failure_retries_cleanly_without_corrupting_payload(self):
        dest = self.root / "stream.bin"

        class PartialStream(io.BytesIO):
            def __init__(self):
                super().__init__(b"partial")
                self.failed = False

            def read(self, size=-1):
                if not self.failed:
                    self.failed = True
                    return b"partial"
                raise URLError(ConnectionResetError("reset mid-stream"))

        with mock.patch.object(
            download, "urlopen", side_effect=[PartialStream(), io.BytesIO(b"complete")]
        ), mock.patch.object(download.time, "sleep"):
            digest = download.download_atomic("https://example.invalid/x", dest, retries=2, backoff=0.1)
        self.assertEqual(dest.read_bytes(), b"complete")
        self.assertEqual(digest, hashlib.sha256(b"complete").hexdigest())

    def test_download_kofam_uses_download_atomic_and_sets_permissions(self):
        ko_list_bytes = gzip.compress(
            b"knum\tthreshold\tscore_type\tdefinition\nK00001\t100.0\tfull\tone\n"
        )
        tar_buf = io.BytesIO()
        with tarfile.open(fileobj=tar_buf, mode="w:gz") as tar:
            hmm_data = b"HMMER3/f [fake]\nNAME  K00001\n//\n"
            info = tarfile.TarInfo(name="profiles/K00001.hmm")
            info.size = len(hmm_data)
            tar.addfile(info, io.BytesIO(hmm_data))
        tar_bytes = tar_buf.getvalue()

        payloads = {
            kofam.BASE_URL + "ko_list.gz": ko_list_bytes,
            kofam.BASE_URL + "profiles.tar.gz": tar_bytes,
        }

        def fake_urlopen(url, timeout=None):
            return io.BytesIO(payloads[url])

        kofam_dir = self.root / "kofam"
        previous_umask = os.umask(0o022)
        try:
            with mock.patch.object(download, "urlopen", side_effect=fake_urlopen):
                kofam.download_kofam(kofam_dir)
        finally:
            os.umask(previous_umask)

        for name in ("ko_list", "profiles.hmm", "manifest.json"):
            path = kofam_dir / name
            self.assertTrue(path.is_file(), name)
            self.assertEqual(path.stat().st_mode & 0o777, 0o644, name)
        manifest = json.loads((kofam_dir / "manifest.json").read_text())
        self.assertEqual(manifest["downloads"]["ko_list.gz"]["sha256"], hashlib.sha256(ko_list_bytes).hexdigest())
        self.assertEqual(manifest["downloads"]["profiles.tar.gz"]["sha256"], hashlib.sha256(tar_bytes).hexdigest())


class TestDownloadEggnogMmseqs(unittest.TestCase):
    def setUp(self):
        self.tmp = tempfile.TemporaryDirectory()
        self.root = Path(self.tmp.name)

    def tearDown(self):
        self.tmp.cleanup()

    def _run_download_smk(self, config: dict, *, dry_run: bool = True, extra_env: dict | None = None,
                          targets: list[str] | None = None):
        cfg = self.root / "config.json"
        cfg.write_text(json.dumps(config), encoding="utf-8")
        cmd = ["snakemake", "-s", str(DOWNLOAD_SMK), "--cores", "1", "--configfile", str(cfg)]
        if dry_run:
            cmd.append("-n")
        if targets:
            cmd.extend(["--", *targets])
        env = {**os.environ, "PYTHONPATH": str(SRC), "XDG_CACHE_HOME": str(self.root / "cache")}
        if env.get("PYTHONUSERBASE"):
            env["PYTHONUSERBASE"] = str(Path(env["PYTHONUSERBASE"]).resolve())
        if extra_env:
            env.update(extra_env)
        return subprocess.run(cmd, cwd=self.root, capture_output=True, text=True, env=env)

    def test_download_smk_schedules_mmseqs_only_when_requested(self):
        db = self.root / "db_default"
        res = self._run_download_smk({"database_dir": str(db), "databases": ["eggnog"]})
        self.assertEqual(res.returncode, 0, res.stderr)
        output = res.stdout + res.stderr
        self.assertIn("download_eggnog", output)
        self.assertNotIn("download_eggnog_mmseqs", output)

        db_mmseqs = self.root / "db_mmseqs"
        res = self._run_download_smk({"database_dir": str(db_mmseqs), "databases": ["eggnog"], "eggnog_mmseqs": True})
        self.assertEqual(res.returncode, 0, res.stderr)
        output = res.stdout + res.stderr
        self.assertIn("rule download_eggnog:", output)
        self.assertIn("rule download_eggnog_mmseqs:", output)

        # Existing DIAMOND-only download: only download_eggnog_mmseqs should run.
        (db_mmseqs / "eggnog").mkdir(parents=True)
        (db_mmseqs / "eggnog" / ".download_complete").touch()
        res = self._run_download_smk({"database_dir": str(db_mmseqs), "databases": ["eggnog"], "eggnog_mmseqs": True})
        self.assertEqual(res.returncode, 0, res.stderr)
        output = res.stdout + res.stderr
        self.assertNotIn("rule download_eggnog:", output)
        self.assertIn("rule download_eggnog_mmseqs:", output)

    def test_success_without_eggnog_assets_does_not_mark_download_complete(self):
        db = self.root / "db_incomplete"
        fake = self.root / "download_eggnog_data.py"
        fake.write_text("#!/bin/sh\nexit 0\n")
        fake.chmod(0o755)
        marker = db / "eggnog" / ".download_complete"
        result = self._run_download_smk(
            {"database_dir": str(db), "databases": ["eggnog"]}, dry_run=False,
            extra_env={"PATH": f"{self.root}{os.pathsep}{os.environ['PATH']}"}, targets=[str(marker)],
        )
        self.assertNotEqual(result.returncode, 0)
        self.assertIn("Incomplete eggNOG database", result.stdout + result.stderr)
        self.assertFalse(marker.exists())

    def test_download_eggnog_mmseqs_passes_flags_and_verifies_files(self):
        db = self.root / "db_exec"
        eggnog_dir = db / "eggnog"
        eggnog_dir.mkdir(parents=True)
        (eggnog_dir / ".download_complete").touch()
        partial_dir = eggnog_dir / "mmseqs"
        partial_dir.mkdir()
        partial_db = partial_dir / "mmseqs.db"
        partial_db.write_bytes(b"partial")
        (eggnog_dir / "eggnog.db").write_bytes(b"annotation database")
        fake_bin = self.root / "bin"
        fake_bin.mkdir()
        args_log = self.root / "args.json"
        script = fake_bin / "download_eggnog_data.py"

        # First: simulate upstream silently skipping MMseqs2 download -> rule must fail.
        script.write_text(
            f"#!{sys.executable}\n"
            "import json, sys\n"
            f"open({str(args_log)!r}, 'w').write(json.dumps(sys.argv[1:]))\n",
            encoding="utf-8",
        )
        script.chmod(script.stat().st_mode | stat.S_IXUSR)
        env = {"PATH": f"{fake_bin}{os.pathsep}{os.environ.get('PATH', '')}"}
        marker = str(eggnog_dir / ".mmseqs_download_complete")
        failed = self._run_download_smk(
            {"database_dir": str(db), "databases": ["eggnog"], "eggnog_mmseqs": True, "kolach_debug": True},
            dry_run=False, extra_env=env, targets=[marker],
        )
        self.assertNotEqual(failed.returncode, 0)
        self.assertIn("MMseqs2 database was not found", failed.stdout + failed.stderr)
        self.assertIn("DEBUG kolach.utils.exec: Running command: download_eggnog_data.py", failed.stderr)
        self.assertFalse((eggnog_dir / ".mmseqs_download_complete").exists())
        self.assertEqual(partial_db.read_bytes(), b"partial")
        recorded_args = json.loads(args_log.read_text(encoding="utf-8"))
        self.assertIn("-D", recorded_args)
        self.assertIn("-M", recorded_args)
        self.assertIn("--release", recorded_args)

        # Second: create the expected MMseqs2 files -> rule succeeds and writes marker.
        script.write_text(
            f"#!{sys.executable}\n"
            "import json, sys\n"
            "from pathlib import Path\n"
            f"open({str(args_log)!r}, 'w').write(json.dumps(sys.argv[1:]))\n"
            "data_dir = Path(sys.argv[sys.argv.index('--data_dir') + 1])\n"
            "assert (data_dir / 'eggnog.db').read_bytes() == b'annotation database'\n"
            "mmseqs_dir = data_dir / 'mmseqs'\n"
            "if mmseqs_dir.exists():\n"
            "    raise SystemExit(0)\n"
            "mmseqs_dir.mkdir()\n"
            "for suffix in ('', '.index', '.dbtype', '_h', '_h.index', '_h.dbtype'):\n"
            "    (mmseqs_dir / f'mmseqs.db{suffix}').write_bytes(b'ok')\n",
            encoding="utf-8",
        )
        script.chmod(script.stat().st_mode | stat.S_IXUSR)
        # A download killed mid-transfer leaves its staging directory; the next one removes it.
        stale = eggnog_dir / ".mmseqs-download-killed"
        stale.mkdir()
        (stale / "mmseqs.tar.gz").write_bytes(b"truncated")
        ok = self._run_download_smk(
            {"database_dir": str(db), "databases": ["eggnog"], "eggnog_mmseqs": True},
            dry_run=False, extra_env=env, targets=[marker],
        )
        self.assertEqual(ok.returncode, 0, ok.stdout + ok.stderr)
        self.assertNotIn("DEBUG kolach.utils.exec", ok.stderr)
        self.assertTrue((eggnog_dir / ".mmseqs_download_complete").is_file())
        self.assertEqual(partial_db.read_bytes(), b"ok")
        self.assertEqual((eggnog_dir / "eggnog.db").read_bytes(), b"annotation database")
        self.assertEqual(list(eggnog_dir.glob(".mmseqs-download-*")), [])

    def test_mmseqs_download_skips_a_stale_staging_directory_it_cannot_remove(self):
        from kolach.methods import eggnog

        eggnog_dir = self.root / "db_stale" / "eggnog"
        eggnog_dir.mkdir(parents=True)
        locked = eggnog_dir / ".mmseqs-download-otheruser"
        (locked / "inner").mkdir(parents=True)
        removable = eggnog_dir / ".mmseqs-download-killed"
        removable.mkdir()
        (removable / "mmseqs.tar.gz").write_bytes(b"truncated")
        locked.chmod(0o500)  # its contents cannot be deleted, like another user's 0700 directory

        def fake_download(args, env, check):
            mmseqs_dir = Path(args[args.index("--data_dir") + 1]) / "mmseqs"
            mmseqs_dir.mkdir()
            for suffix in ("", ".index", ".dbtype", "_h", "_h.index", "_h.dbtype"):
                (mmseqs_dir / f"mmseqs.db{suffix}").write_bytes(b"ok")

        stderr = io.StringIO()
        with mock.patch.object(eggnog, "run_command", side_effect=fake_download), \
                mock.patch.object(eggnog, "ensure_package_data_dir"), mock.patch("sys.stderr", stderr):
            try:
                eggnog.download_mmseqs_database(eggnog_dir)
            finally:
                locked.chmod(0o700)
        self.assertIsNotNone(eggnog.mmseqs_database(eggnog_dir))
        self.assertFalse(removable.exists())
        self.assertTrue(locked.exists())
        self.assertIn("Could not remove stale eggNOG MMseqs2 staging directory", stderr.getvalue())
        self.assertEqual(stat.S_IMODE((eggnog_dir / ".mmseqs-download.lock").stat().st_mode), 0o664)


if __name__ == "__main__":
    unittest.main()
