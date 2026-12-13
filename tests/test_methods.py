"""Unit tests for the method wrappers (KOfam, eggNOG, DeepKOALA) without external tools."""
import argparse
import csv
import io
import os
from pathlib import Path
import shutil
import subprocess
import tempfile
import unittest
from unittest import mock
from urllib.error import URLError

from kolach.utils import download
from kolach.methods import deepkoala, eggnog, kofam


def _profiles():
    return {
        "K00001": {"knum": "K00001", "threshold": 100.0, "score_type": "full", "definition": "one"},
        "K00002": {"knum": "K00002", "threshold": 100.0, "score_type": "domain", "definition": "two"},
        "K00003": {"knum": "K00003", "threshold": 200.0, "score_type": "full", "definition": "three"},
    }


def _hit(gene, ko, bit, ev, dbit=None, dev=None):
    return {"gene_id": gene, "ko": ko, "bit_score": bit, "e_value": ev,
            "domain_bit_score": bit if dbit is None else dbit,
            "domain_e_value": ev if dev is None else dev}


class TestKofamAssignHits(unittest.TestCase):
    def assign(self, hits, **kwargs):
        rows = kofam.assign_hits(hits, _profiles(), **kwargs)
        return [(row["gene_id"], row["ko"], row["assignment"]) for row in rows]

    def test_threshold_is_inclusive(self):
        self.assertEqual(self.assign([_hit("g", "K00001", 100.0, 1.0)]), [("g", "K00001", "threshold")])
        self.assertEqual(self.assign([_hit("g", "K00001", 99.9, 1.0)]), [])

    def test_domain_profiles_use_domain_scores(self):
        hits = [_hit("g", "K00002", 50.0, 1.0, dbit=150.0, dev=1e-30)]
        self.assertEqual(self.assign(hits), [("g", "K00002", "threshold")])
        hits = [_hit("g", "K00002", 150.0, 1e-30, dbit=50.0, dev=1.0)]
        self.assertEqual(self.assign(hits), [])

    def test_rescue_requires_strictly_greater_score_and_evalue(self):
        # 0.75 * 100 = 75: strictly greater is required for rescue.
        self.assertEqual(self.assign([_hit("g", "K00001", 75.0, 1e-10)]), [])
        self.assertEqual(self.assign([_hit("g", "K00001", 75.1, 1e-10)]), [("g", "K00001", "rescued")])
        # E-value cutoff is inclusive.
        self.assertEqual(self.assign([_hit("g", "K00001", 80.0, 1e-5)]), [("g", "K00001", "rescued")])
        self.assertEqual(self.assign([_hit("g", "K00001", 80.0, 2e-5)]), [])

    def test_rescue_only_for_unannotated_genes_with_unique_candidate(self):
        # Gene already annotated above threshold: no rescue.
        hits = [_hit("g", "K00001", 150.0, 1e-30), _hit("g", "K00003", 180.0, 1e-30)]
        self.assertEqual(self.assign(hits), [("g", "K00001", "threshold")])
        # Two distinct rescue candidates: ambiguous, no rescue.
        hits = [_hit("g", "K00001", 80.0, 1e-10), _hit("g", "K00003", 160.0, 1e-10)]
        self.assertEqual(self.assign(hits), [])
        # The same KO hit twice is still a unique candidate; best E-value row is kept.
        hits = [_hit("g", "K00001", 80.0, 1e-10), _hit("g", "K00001", 90.0, 1e-20)]
        rows = kofam.assign_hits(hits, _profiles())
        self.assertEqual(len(rows), 1)
        self.assertEqual(rows[0]["bit_score"], 90.0)

    def test_rescue_can_be_disabled_and_tuned(self):
        hits = [_hit("g", "K00001", 80.0, 1e-10)]
        self.assertEqual(self.assign(hits, rescue=False), [])
        self.assertEqual(self.assign(hits, fraction=0.9), [])
        self.assertEqual(self.assign(hits, evalue=1e-12), [])

    def test_invalid_parameters(self):
        with self.assertRaises(ValueError):
            kofam.assign_hits([], _profiles(), fraction=1.5)
        with self.assertRaises(ValueError):
            kofam.assign_hits([], _profiles(), evalue=-1)

    def test_output_sorted(self):
        hits = [_hit("b", "K00001", 150.0, 1e-30), _hit("a", "K00003", 250.0, 1e-30),
                _hit("a", "K00001", 150.0, 1e-30)]
        self.assertEqual(self.assign(hits), [("a", "K00001", "threshold"), ("a", "K00003", "threshold"),
                                             ("b", "K00001", "threshold")])


class TestKofamParsing(unittest.TestCase):
    def setUp(self):
        self.tmp = tempfile.TemporaryDirectory()
        self.dir = Path(self.tmp.name)

    def tearDown(self):
        self.tmp.cleanup()

    def test_parse_hits(self):
        table = self.dir / "hits.tbl"
        table.write_text(
            "# header\n\n"
            "gene1 - K00001 - 1.5e-30 105.2 0.0 2e-29 101.0 0.0 1.0 1 1 1 1 1 1 1 some target description\n"
        )
        self.assertEqual(list(kofam.parse_hits(table)), [{
            "gene_id": "gene1", "ko": "K00001", "e_value": 1.5e-30, "bit_score": 105.2,
            "domain_e_value": 2e-29, "domain_bit_score": 101.0,
        }])
        table.write_text("gene1 - K00001 - 1.5e-30\n")
        with self.assertRaises(ValueError):
            list(kofam.parse_hits(table))

    def test_count_proteins(self):
        fasta = self.dir / "p.faa"
        fasta.write_text(">a desc\nMK\nLL\n\n>b\nM\n")
        self.assertEqual(kofam.count_proteins(fasta), 2)
        for bad in (">a\nM\n>a\nM\n", ">a\n>b\nM\n", "MK\n>a\nM\n", ">a\nM\n>b\n", "", ">\nM\n"):
            fasta.write_text(bad)
            with self.assertRaises(ValueError, msg=bad):
                kofam.count_proteins(fasta)

    def test_read_profiles_skips_missing_thresholds(self):
        ko_list = self.dir / "ko_list"
        ko_list.write_text(
            "knum\tthreshold\tscore_type\tdefinition\n"
            "K00001\t100.5\tfull\tone\n"
            "K00002\t-\t-\ttwo\n"
        )
        profiles = kofam.read_profiles(ko_list)
        self.assertEqual(set(profiles), {"K00001"})
        self.assertEqual(profiles["K00001"]["threshold"], 100.5)

    def make_kofam_db(self):
        """Two small real profiles (K00001, K00002) and proteins that hit them to varying degrees."""
        from pyhmmer.easel import Alphabet, TextMSA, TextSequence
        from pyhmmer.plan7 import Background, Builder

        amino = Alphabet.amino()
        families = {
            "K00001": ["MKVLAAGIVGLLLAAPAQAEEKSWTDLAKRLGIPVEEL", "MKVLAAGIVGALLAAPAHAEEKSWTDLAKRLGLPVEEL",
                       "MKILAAGLVGLLLSAPAQAEDKSWTELAKRIGIPVDEL"],
            "K00002": ["GSHMTRYDLPEWVKKAIEEGRFNTQEHFLAQ", "GSHMTRYELPEWVRKAIEEGRFNTEEHFLSQ",
                       "GAHMTKYDLPEWVKKALEEGKFNTQEHFLAQ"],
        }
        db = self.dir / "db" / "kofam"
        db.mkdir(parents=True)
        with open(db / "profiles.hmm", "wb") as handle:
            for name, members in families.items():
                msa = TextMSA(name=name.encode(), sequences=[
                    TextSequence(name=f"s{i}".encode(), sequence=seq) for i, seq in enumerate(members)])
                hmm, _, _ = Builder(amino).build_msa(msa.digitize(amino), Background(amino))
                hmm.write(handle)
        (db / "ko_list").write_text("knum\tthreshold\tscore_type\tdefinition\n"
                                    "K00001\t40\tfull\tone\nK00002\t30\tdomain\ttwo\n")
        fasta = self.dir / "p.faa"
        fasta.write_text(
            ">g1 strong K00001\nMKVLAAGIVGLLLAAPAQAEEKSWTDLAKRLGIPVEEL\n"
            ">g2 weaker K00001\nMKVLSAGIVGALLTAPAQSEEKAWTDLSKRLGIPVQEL\n"
            ">g3 K00002\nGSHMTRYDLPEWVKKAIEEGRFNTQEHFLAQ\n"
            ">g4 unrelated\nWWWWPPPPCCCCHHHHWWWWPPPPCCCCHHHH\n"
            ">g5 both\nMKVLAAGIVGLLLAAPAQAEEKSWTDLAKRLGIPVEELGSHMTRYDLPEWVKKAIEEGRFNTQEHFLAQ\n")
        return db, fasta

    def test_check_dependencies_requires_pyhmmer(self):
        with mock.patch.dict("sys.modules", {"pyhmmer": None}):
            with self.assertRaisesRegex(ImportError, "pyhmmer"):
                kofam.check_dependencies()

    def test_annotate_with_pyhmmer_is_thread_independent(self):
        db, fasta = self.make_kofam_db()
        outputs = []
        for threads in (1, 3):
            args = argparse.Namespace(database_dir=str(db.parent), protein_fasta=str(fasta), threads=threads)
            out = io.StringIO()
            kofam.annotate(args, out)
            outputs.append(out.getvalue())
        self.assertEqual(outputs[0], outputs[1])
        rows = list(csv.DictReader(io.StringIO(outputs[0]), delimiter="\t"))
        self.assertEqual(list(rows[0]), kofam.FIELDS)
        calls = {(row["gene_id"], row["ko"]) for row in rows}
        self.assertTrue({("g1", "K00001"), ("g3", "K00002"), ("g5", "K00001"), ("g5", "K00002")} <= calls)
        self.assertNotIn("g4", {gene for gene, _ in calls})

    def test_search_hits_match_tblout_values(self):
        db, fasta = self.make_kofam_db()
        hits = list(kofam.search_hits(db / "profiles.hmm", fasta, 5))
        self.assertEqual([hit["ko"] for hit in hits], sorted(hit["ko"] for hit in hits))  # profile order
        for hit in hits:
            # Rounded as the tblout prints them.
            self.assertEqual(hit["bit_score"], float(f"{hit['bit_score']:.1f}"))
            self.assertEqual(hit["e_value"], float(f"{hit['e_value']:.2g}"))
        relaxed = list(kofam.search_hits(db / "profiles.hmm", fasta, 5, no_prefiltering=True))
        self.assertGreaterEqual(len(relaxed), len(hits))

    def test_search_hits_equal_hmmer_tblout_writer(self):
        """HMMER's own --tblout writer (through pyhmmer) is the reference; runs without the CLI."""
        import pyhmmer
        from pyhmmer.easel import Alphabet, SequenceFile
        from pyhmmer.plan7 import HMMFile

        db, fasta = self.make_kofam_db()
        with SequenceFile(str(fasta), format="fasta", digital=True, alphabet=Alphabet.amino()) as handle:
            sequences = handle.read_block()
        for relaxed in (False, True):
            with self.subTest(no_prefiltering=relaxed):
                options = {"Z": 5, "domZ": 5, **({"T": -20, "domT": -20} if relaxed else {})}
                buffer = io.BytesIO()
                with HMMFile(str(db / "profiles.hmm")) as hmms:
                    for index, hits in enumerate(pyhmmer.hmmsearch(hmms, sequences, cpus=1, **options)):
                        hits.write(buffer, format="targets", header=index == 0)
                table = self.dir / "writer.tbl"
                table.write_bytes(buffer.getvalue())
                reference = list(kofam.parse_hits(table))
                self.assertTrue(reference)
                self.assertEqual(list(kofam.search_hits(db / "profiles.hmm", fasta, 5, threads=2,
                                                        no_prefiltering=relaxed)), reference)

    @unittest.skipUnless(shutil.which("hmmsearch"), "HMMER hmmsearch not installed")
    def test_search_hits_equal_hmmsearch_tblout(self):
        db, fasta = self.make_kofam_db()
        for extra, relaxed in (([], False), (["-T", "-20", "--domT", "-20"], True)):
            with self.subTest(no_prefiltering=relaxed):
                table = self.dir / "hits.tbl"
                subprocess.run(["hmmsearch", "--cpu", "1", "--noali", "-o", os.devnull, "--tblout", str(table),
                                "-Z", "5", "--domZ", "5", *extra, str(db / "profiles.hmm"), str(fasta)], check=True)
                self.assertEqual(list(kofam.search_hits(db / "profiles.hmm", fasta, 5, threads=2,
                                                        no_prefiltering=relaxed)),
                                 list(kofam.parse_hits(table)))

class TestEggnog(unittest.TestCase):
    def test_optional(self):
        for value in (None, "", "None", "none", " NONE "):
            self.assertIsNone(eggnog._optional(value))
        for value in ("fast", 0, 2.5, "/tmp"):
            self.assertEqual(eggnog._optional(value), value)

    def test_package_data_dir_points_next_to_package(self):
        spec = mock.Mock(origin=str(Path("/env/lib/site/eggnogmapper/__init__.py")))
        with mock.patch("importlib.util.find_spec", return_value=spec):
            self.assertEqual(eggnog._package_data_dir(), Path("/env/lib/site/data").resolve())
        with mock.patch("importlib.util.find_spec", return_value=None), \
                mock.patch("sysconfig.get_paths", return_value={"purelib": "/purelib"}):
            self.assertEqual(eggnog._package_data_dir(), Path("/purelib") / "data")

    def test_annotate_builds_command(self):
        with tempfile.TemporaryDirectory() as tmp:
            tmp = Path(tmp)
            (tmp / "db" / "eggnog").mkdir(parents=True)
            (tmp / "db" / "eggnog" / "eggnog.db").write_text("")
            calls = []

            def fake_run(cmd, env, check=True):
                calls.append(cmd)
                out_dir = Path(cmd[cmd.index("--output_dir") + 1])
                (out_dir / "eggnog_res.emapper.annotations").write_text(
                    "## meta\n#query\tKEGG_ko\ng1\tko:K00001\n## end\n")
                return mock.Mock(returncode=0)

            args = argparse.Namespace(
                database_dir=str(tmp / "db"), protein_fasta=str(tmp / "p.faa"), threads=3,
                eggnog_mode="diamond", eggnog_sensmode="none", eggnog_temp_dir=None,
                eggnog_dmnd_block_size="2.5", eggnog_dmnd_index_chunks=4,
            )
            with mock.patch("shutil.which", return_value="/bin/emapper.py"), \
                    mock.patch.object(eggnog, "run_command", fake_run), \
                    mock.patch.object(eggnog, "ensure_package_data_dir"):
                eggnog.annotate(args, tmp / "out.tsv")
            cmd = calls[0]
            self.assertNotIn("--dmnd_sensmode", cmd)
            self.assertEqual(cmd[cmd.index("--dmnd_block_size") + 1], "2.5")
            self.assertEqual(cmd[cmd.index("--dmnd_index_chunks") + 1], "4")
            self.assertEqual(cmd[cmd.index("--cpu") + 1], "3")
            self.assertEqual((tmp / "out.tsv").read_text(), "query\tKEGG_ko\ng1\tko:K00001\n")

    def test_annotate_requires_emapper(self):
        args = argparse.Namespace(database_dir="db", protein_fasta="p.faa")
        with mock.patch("shutil.which", return_value=None):
            with self.assertRaisesRegex(FileNotFoundError, "emapper.py"):
                eggnog.annotate(args, "out.tsv")


class TestDeepkoalaDownloads(unittest.TestCase):
    def test_download_atomic_keeps_previous_file_on_failure(self):
        with tempfile.TemporaryDirectory() as tmp:
            dest = Path(tmp) / "weights_full.pt"
            dest.write_bytes(b"previous")

            class Broken(io.BytesIO):
                def read(self, size=-1):
                    raise URLError("connection reset")

            with mock.patch.object(download, "urlopen", side_effect=lambda *args, **kwargs: Broken()), \
                    mock.patch.object(download.time, "sleep"):
                with self.assertRaises(URLError):
                    download.download_atomic("https://example.invalid/x", dest)
            self.assertEqual(dest.read_bytes(), b"previous")
            self.assertEqual(sorted(p.name for p in Path(tmp).iterdir()), ["weights_full.pt"])

            with mock.patch.object(download, "urlopen", return_value=io.BytesIO(b"new weights")):
                digest = download.download_atomic("https://example.invalid/x", dest)
            self.assertEqual(dest.read_bytes(), b"new weights")
            self.assertEqual(len(digest), 64)

    def test_download_atomic_uses_umask_permissions(self):
        # mkstemp makes 0600 files; a shared database directory needs group read.
        with tempfile.TemporaryDirectory() as tmp:
            dest = Path(tmp) / "file"
            previous = os.umask(0o022)
            try:
                with mock.patch.object(download, "urlopen", return_value=io.BytesIO(b"data")):
                    download.download_atomic("https://example.invalid/x", dest)
            finally:
                os.umask(previous)
            self.assertEqual(dest.stat().st_mode & 0o777, 0o644)

    def test_resolve_release(self):
        with mock.patch.object(deepkoala, "get_available_releases", return_value=["202501", "202608"]):
            self.assertEqual(deepkoala.resolve_release("latest"), "202608")
            self.assertEqual(deepkoala.resolve_release(202501), "202501")
            with self.assertRaisesRegex(ValueError, "not found"):
                deepkoala.resolve_release("209912")

    def test_check_dependencies(self):
        with mock.patch("importlib.util.find_spec", return_value=None):
            with self.assertRaisesRegex(ImportError, "deepkoala"):
                deepkoala.check_dependencies()


if __name__ == "__main__":
    unittest.main()
