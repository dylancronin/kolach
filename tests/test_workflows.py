"""Snakemake dry runs of the bundled workflows (skipped when snakemake is unavailable)."""
import importlib.util
import json
import os
import re
from pathlib import Path
import shutil
import subprocess
import sys
import tempfile
import unittest

WORKFLOWS = Path(__file__).resolve().parents[1] / "src" / "kolach" / "workflows"
SRC = WORKFLOWS.parents[1]


@unittest.skipUnless(shutil.which("snakemake"), "snakemake not installed")
class TestWorkflowDryRun(unittest.TestCase):
    def setUp(self):
        self.tmp = tempfile.TemporaryDirectory()
        self.dir = Path(self.tmp.name)
        # Path with characters that `--config key=value` parsing used to mangle.
        self.db = self.dir / "db: x,y"
        (self.db / "kofam").mkdir(parents=True)
        (self.db / "kofam" / "profiles.hmm").write_text("")
        (self.db / "kofam" / "ko_list").write_text("")
        (self.db / "eggnog").mkdir()
        (self.db / "eggnog" / ".download_complete").write_text("")
        self.fasta = self.dir / "proteins.faa"
        self.fasta.write_text(">g1\nMK\n")

    def tearDown(self):
        self.tmp.cleanup()

    def dry_run(self, snakefile, config, extra=(), extra_env=None):
        config_path = self.dir / "config.json"
        config_path.write_text(json.dumps(config))
        env = dict(os.environ, PYTHONPATH=os.pathsep.join(filter(None, [str(SRC), os.environ.get("PYTHONPATH")])))
        env["XDG_CACHE_HOME"] = str(self.dir / "cache")
        env.update(extra_env or {})
        cores = ["--local-cores", "1"] if extra else ["--cores", "1"]
        result = subprocess.run(
            ["snakemake", "-n", "-s", str(WORKFLOWS / snakefile), *cores, *extra,
             "--configfile", str(config_path), "--directory", str(self.dir)],
            capture_output=True, text=True, env=env,
        )
        self.assertEqual(result.returncode, 0, result.stdout + result.stderr)
        return result.stdout + result.stderr

    def test_annotate_all_methods_with_pathways(self):
        out = self.dry_run("annotate.smk", {
            "database_dir": str(self.db), "protein_fasta": str(self.fasta),
            "output_dir": str(self.dir / "out"), "databases": ["kofam", "eggnog", "deepkoala"],
            "threads": 1, "add_pathways": True, "skip_bitscore_heuristic": False,
            "detail": True, "deepkoala_release": "latest",
        })
        for rule in ("annotate_kofam", "annotate_eggnog", "annotate_deepkoala",
                     "integrate_annotations", "annotate_pathways"):
            self.assertIn(rule, out)

    def test_annotate_kofam_only(self):
        out = self.dry_run("annotate.smk", {
            "database_dir": str(self.db), "protein_fasta": str(self.fasta),
            "output_dir": str(self.dir / "out"), "databases": ["kofam"],
        })
        self.assertIn("annotate_kofam", out)
        self.assertNotIn("predict_genes", out)
        self.assertNotIn("annotate_pathways", out)

    def test_annotate_genome_fasta_runs_predict_genes_before_annotation(self):
        genome = self.dir / "genome.fna"
        genome.write_text(">contig1\nATGAAACCCGGGTTTTAA\n")
        out = self.dry_run("annotate.smk", {
            "database_dir": str(self.db), "genome_fasta": str(genome),
            "output_dir": str(self.dir / "out"), "databases": ["kofam"],
        })
        for expected in ("predict_genes", "prodigal_proteins.faa", "prodigal_genes.fna",
                         "prodigal_genes.gff", "annotate_kofam", "integrate_annotations"):
            self.assertIn(expected, out)
        self.assertLess(out.index("rule predict_genes:"), out.index("rule annotate_kofam:"))

    def test_download_kofam_eggnog_and_kegg(self):
        empty = self.dir / "empty_db"
        out = self.dry_run("download.smk", {"database_dir": str(empty), "databases": ["kofam", "eggnog"]})
        for rule in ("download_kofam", "download_eggnog", "download_kegg_hierarchy",
                     "download_kegg_modules", "kegg_modules.json"):
            self.assertIn(rule, out)

    def test_download_dbcan_and_kegg(self):
        out = self.dry_run("download.smk", {
            "database_dir": str(self.dir / "empty_db"), "databases": ["dbcan"],
        })
        for target in ("download_dbcan", "download_kegg_hierarchy", "manifest.json",
                       "CAZy.dmnd", "dbCAN.hmm", "dbCAN-sub.hmm", "fam-substrate-mapping.tsv"):
            self.assertIn(target, out)

    def test_refresh_kegg_replaces_both_files_and_keeps_them_on_failure(self):
        from tests.test_kegg_modules import flat_entry, module_record, write_fixture_cache

        cache = write_fixture_cache(self.db, {"M00001": module_record("K00001")})
        hierarchy = self.db / "ko00001.json"
        hierarchy.write_text(json.dumps({"name": "old", "children": []}))
        originals = cache.read_bytes(), hierarchy.read_bytes()
        env = {**os.environ, "PYTHONPATH": os.pathsep.join([str(self.dir), str(SRC)]),
               "XDG_CACHE_HOME": str(self.dir / "cache")}
        command = [sys.executable, "-m", "kolach.cli", "download", "-D", str(self.db), "-K"]

        def run(fake):
            (self.dir / "sitecustomize.py").write_text(fake)
            return subprocess.run(command, cwd=self.dir, capture_output=True, text=True, env=env)

        def fake(hierarchy_fails, modules_fail):
            return ("import json\n"
                    "from pathlib import Path\n"
                    "from kolach import pathways\n"
                    "from kolach.metabolism import modules\n"
                    f"listing, batch = {listing!r}, {batch!r}\n"
                    "def fetch_modules(endpoint):\n"
                    f"    if {modules_fail}:\n"
                    "        raise OSError('offline test: KEGG modules unavailable')\n"
                    "    return listing if endpoint.startswith('list') else batch\n"
                    "def fetch_hierarchy(request, destination, validate=None):\n"
                    f"    if {hierarchy_fails}:\n"
                    "        raise OSError('offline test: KEGG hierarchy unavailable')\n"
                    "    Path(destination).write_text(json.dumps({'name': 'new', 'children': []}))\n"
                    "modules._fetch = fetch_modules\n"
                    "pathways.download_atomic = fetch_hierarchy\n"
                    "modules.time.sleep = lambda seconds: None\n")

        listing, batch = "M00002\tNew module\n", flat_entry("M00002", "K00002")
        # Both refreshes fail: each is attempted and each old file is kept.
        failed = run(fake(True, True))
        output = failed.stdout + failed.stderr
        self.assertNotEqual(failed.returncode, 0, output)
        self.assertIn("KEGG hierarchy unavailable", output)
        self.assertIn("KEGG modules unavailable", output)
        self.assertEqual((cache.read_bytes(), hierarchy.read_bytes()), originals)

        # Only the hierarchy fails: the module cache is still refreshed.
        partial = run(fake(True, False))
        self.assertNotEqual(partial.returncode, 0, partial.stdout + partial.stderr)
        self.assertEqual(hierarchy.read_bytes(), originals[1])
        self.assertEqual(list(json.loads(cache.read_text())["modules"]), ["M00002"])
        cache.write_bytes(originals[0])

        refreshed = run(fake(False, False))
        self.assertEqual(refreshed.returncode, 0, refreshed.stdout + refreshed.stderr)
        self.assertEqual(list(json.loads(cache.read_text())["modules"]), ["M00002"])
        self.assertEqual(json.loads(hierarchy.read_text())["name"], "new")
        # No database was selected, so nothing else is downloaded.
        self.assertNotIn("download_kofam", refreshed.stdout + refreshed.stderr)

    def test_failed_kegg_module_refresh_keeps_existing_cache(self):
        from tests.test_kegg_modules import module_record, write_fixture_cache

        cache = write_fixture_cache(self.db, {"M00001": module_record("K00001")})
        original = cache.read_bytes()
        config = self.dir / "config.json"
        config.write_text(json.dumps({"database_dir": str(self.db), "databases": ["kofam"]}))
        (self.dir / "sitecustomize.py").write_text(
            "from kolach.metabolism import modules\n"
            "def fail(endpoint):\n"
            "    raise OSError('offline test: KEGG unavailable')\n"
            "modules._fetch = fail\n"
        )
        env = {**os.environ, "PYTHONPATH": os.pathsep.join([str(self.dir), str(SRC)]),
               "XDG_CACHE_HOME": str(self.dir / "cache")}
        result = subprocess.run(
            ["snakemake", "-s", str(WORKFLOWS / "download.smk"), "--cores", "1",
             "--configfile", str(config), "--directory", str(self.dir), "--force", str(cache)],
            capture_output=True, text=True, env=env,
        )
        self.assertNotEqual(result.returncode, 0, result.stdout + result.stderr)
        self.assertIn("offline test: KEGG unavailable", result.stdout + result.stderr)
        self.assertEqual(cache.read_bytes(), original)


    def test_download_deepkoala_uses_release_resolved_by_cli(self):
        # Under --executor slurm the CLI resolves the release once; submitted jobs
        # must not query GenomeNet again (a dead proxy makes any lookup fail).
        dead = "http://127.0.0.1:9"
        out = self.dry_run("download.smk", {
            "database_dir": str(self.dir / "empty_db"), "databases": ["deepkoala"],
            "deepkoala_release": "202608", "deepkoala_release_resolved": True,
        }, extra_env={"http_proxy": dead, "https_proxy": dead, "HTTP_PROXY": dead, "HTTPS_PROXY": dead})
        self.assertIn("deepkoala/202608/manifest.json", out)

    def test_download_graftm_and_kegg(self):
        out = self.dry_run("download.smk", {
            "database_dir": str(self.dir / "empty_db"), "databases": ["graftm"],
        })
        for target in ("download_graftm", "download_kegg_hierarchy", "graftm/manifest.json"):
            self.assertIn(target, out)

    @unittest.skipUnless(importlib.util.find_spec("snakemake_executor_plugin_slurm"),
                         "Slurm executor plugin not installed")
    def test_annotate_slurm_profile_resources_and_localrules(self):
        genome = self.dir / "genome.fna"
        genome.write_text(">contig1\nATGAAACCCGGGTTTTAA\n")
        out = self.dry_run("annotate.smk", {
            "database_dir": str(self.db), "genome_fasta": str(genome),
            "output_dir": str(self.dir / "out"), "databases": ["kofam", "eggnog", "deepkoala"],
            "add_pathways": True, "deepkoala_resources": {"gpu": 1, "slurm_partition": "gpu"},
        }, extra=["--executor", "slurm", "--jobs", "4", "--workflow-profile", str(WORKFLOWS / "profiles" / "slurm"),
                  "--default-resources", "slurm_account=TEST"])
        blocks = {}
        for block in re.split(r"^(?:local)?rule ", out, flags=re.M)[1:]:
            name, _, body = block.partition(":")
            blocks[name] = body.split("\n[", 1)[0]
        self.assertIn("mem_mb=32000", blocks["predict_genes"])
        self.assertIn("runtime=120", blocks["predict_genes"])
        self.assertIn("mem_mb=64000", blocks["annotate_eggnog"])
        self.assertIn("runtime=720", blocks["annotate_eggnog"])
        self.assertIn("mem_mb=32000", blocks["annotate_kofam"])
        self.assertIn("gpu=1", blocks["annotate_deepkoala"])
        self.assertIn("slurm_partition=gpu", blocks["annotate_deepkoala"])
        self.assertNotIn("gpu=", blocks["annotate_kofam"])

    def test_light_rules_are_localrules(self):
        # Light steps run in the controller job; heavy ones must be submitted.
        local = set()
        for path in [WORKFLOWS / "annotate.smk", WORKFLOWS / "download.smk", *WORKFLOWS.glob("rules/*.smk")]:
            for line in path.read_text().splitlines():
                if line.startswith("localrules:"):
                    local.update(name.strip() for name in line.split(":", 1)[1].split(","))
        self.assertEqual(local, {"all", "integrate_annotations", "annotate_pathways", "specialise_genomes",
                                 "download_kegg_hierarchy", "download_kegg_modules"})

    def test_specialisations_require_dbcan(self):
        config_path = self.dir / "config.json"
        config_path.write_text(json.dumps({
            "database_dir": str(self.db), "protein_fasta": str(self.fasta),
            "output_dir": str(self.dir / "out"), "databases": ["kofam"], "add_specialisations": True,
        }))
        env = dict(os.environ, PYTHONPATH=os.pathsep.join(filter(None, [str(SRC), os.environ.get("PYTHONPATH")])))
        result = subprocess.run(
            ["snakemake", "-n", "-s", str(WORKFLOWS / "annotate.smk"), "--cores", "1",
             "--configfile", str(config_path), "--directory", str(self.dir)],
            capture_output=True, text=True, env=env)
        self.assertNotEqual(result.returncode, 0)
        self.assertIn("requires dbcan", result.stdout + result.stderr)


if __name__ == "__main__":
    unittest.main()
