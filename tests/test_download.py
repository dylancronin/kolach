"""Unit tests for kolach.utils.download retry/backoff and kofam.download_kofam."""
import gzip
import hashlib
import io
import json
import os
from pathlib import Path
import socket
import ssl
import tarfile
import tempfile
import unittest
from unittest import mock
from urllib.error import HTTPError, URLError

from kolach.methods import kofam
from kolach.utils import download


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


if __name__ == "__main__":
    unittest.main()
