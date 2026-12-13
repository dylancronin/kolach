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
        for name in ("eggnog.db", "eggnog.taxa.db", "eggnog_proteins.dmnd"):
            (self.db / "eggnog" / name).write_text("fixture")
        self.fasta = self.dir / "proteins.faa"
        self.fasta.write_text(">g1\nMK\n")

    def tearDown(self):
        self.tmp.cleanup()

    def dry_run(self, snakefile, config, extra=(), extra_env=None, targets=()):
        config_path = self.dir / "config.json"
        config_path.write_text(json.dumps(config))
        env = dict(os.environ, PYTHONPATH=os.pathsep.join(filter(None, [str(SRC), os.environ.get("PYTHONPATH")])))
        env["XDG_CACHE_HOME"] = str(self.dir / "cache")
        env.update(extra_env or {})
        cores = ["--local-cores", "1"] if extra else ["--cores", "1"]
        result = subprocess.run(
            ["snakemake", "-n", *targets, "-s", str(WORKFLOWS / snakefile), *cores, *extra,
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

    def test_eggnog_index_change_reruns_with_unchanged_marker(self):
        out = self.dir / "out"
        table = out / "tools/eggnog/annotations.tsv"
        table.parent.mkdir(parents=True)
        table.write_text("previous result")
        config = {"database_dir": str(self.db), "protein_fasta": str(self.fasta),
                  "output_dir": str(out), "databases": ["eggnog"], "keep_tool_outputs": True}
        index = self.db / "eggnog/eggnog_proteins.dmnd"
        for path in [self.fasta, *(self.db / "eggnog").iterdir()]:
            os.utime(path, (1, 1))
        os.utime(table, (2, 2))
        before = self.dry_run("annotate.smk", config, targets=[str(table)])
        self.assertNotIn("rule annotate_eggnog:", before)
        index.write_text("replacement index")
        after = self.dry_run("annotate.smk", config, targets=[str(table)])
        self.assertIn("rule annotate_eggnog:", after)
        self.assertIn(str(index), after)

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
        for expected in ("predict_genes", "genes/proteins.faa", "genes/genes.fna",
                         "genes/genes.gff", "annotate_kofam", "integrate_annotations"):
            self.assertIn(expected, out)
        self.assertLess(out.index("rule predict_genes:"), out.index("rule annotate_kofam:"))

    def test_annotate_several_protein_fastas_runs_each_genome_on_its_own(self):
        first, second = self.dir / "mag_a.faa", self.dir / "mag_b.faa"
        first.write_text(">g1\nMK\n")
        second.write_text(">g1\nMV\n")
        out = self.dry_run("annotate.smk", {
            "database_dir": str(self.db), "output_dir": str(self.dir / "out"), "databases": ["kofam"],
            "genomes": [{"name": "mag_a", "fasta": str(first)}, {"name": "mag_b", "fasta": str(second)}],
            "input_type": "protein",
        })
        self.assertEqual(out.count("rule annotate_kofam:"), 2)
        self.assertEqual(out.count("rule integrate_annotations:"), 2)
        self.assertNotIn("predict_genes", out)
        # Each genome's search reads its own FASTA and writes into its own run directory.
        blocks = re.split(r"^(?:local)?rule ", out, flags=re.M)
        kofam = [block for block in blocks if block.startswith("annotate_kofam:")]
        for name, fasta in (("mag_a", first), ("mag_b", second)):
            tool_table = f"out/tools/kofam/{name}.tsv"
            self.assertTrue(any(f"input: {fasta}" in block and tool_table in block for block in kofam), out)
        combine = next(block for block in blocks if block.startswith("combine_genomes:"))
        for expected in (".per_genome/mag_a/kolach_annotations.tsv",
                         ".per_genome/mag_b/kolach_evidence.tsv",
                         "out/annotations/kolach_annotations.tsv",
                         "out/annotations/kolach_evidence.tsv"):
            self.assertIn(expected, combine)

    def test_annotate_several_genomes_predicts_and_specialises_each_genome(self):
        from kolach.methods.dbcan import ASSETS
        from kolach.metabolism.modules import MODULES_CACHE

        (self.db / "dbcan").mkdir()
        for name in ASSETS:
            (self.db / "dbcan" / name).write_text("")
        (self.db / "graftm").mkdir()
        for name in (".download_complete", "manifest.json"):
            (self.db / "graftm" / name).write_text("{}")
        (self.db / MODULES_CACHE).write_text("{}")
        genomes = []
        for name in ("mag.1", "mag_2"):  # a dot must not leak into another genome's wildcard
            path = self.dir / f"{name}.fna"
            path.write_text(">contig1\nATGAAACCCGGGTTTTAA\n")
            genomes.append({"name": name, "fasta": str(path)})
        out = self.dry_run("annotate.smk", {
            "database_dir": str(self.db), "output_dir": str(self.dir / "out"), "databases": ["kofam", "dbcan"],
            "genomes": genomes, "input_type": "genome", "add_specialisations": True,
        })
        for rule in ("predict_genes", "annotate_dbcan", "annotate_graftm", "specialise_genomes"):
            self.assertEqual(out.count(f"rule {rule}:"), 2, rule)
        for expected in ("genes/mag.1.faa", "genes/mag_2.gff",
                         ".per_genome/mag.1/kolach_specialisations.tsv",
                         "out/metabolism/kolach_kegg_modules.tsv"):
            self.assertIn(expected, out)
        # Each genome is specialised as that genome, with no gene-genome map.
        specialise_blocks = [part for part in re.split(r"^(?:local)?rule ", out, flags=re.M)
                             if part.startswith("specialise_genomes:")]
        specialise_inputs = [next(line for line in block.splitlines() if line.startswith("    input:"))
                             for block in specialise_blocks]
        self.assertEqual(len(specialise_inputs), 2)
        self.assertTrue(all("tools/graftm/" in line and "kolach_annotations.tsv" in line for line in specialise_inputs))
        self.assertFalse(any("kolach_gene_genome_map.tsv" in line for line in specialise_inputs))

    def test_gzipped_protein_inputs_are_decompressed_for_the_tools(self):
        import gzip

        packed = self.dir / "mag_z.faa.gz"
        with gzip.open(packed, "wt") as handle:
            handle.write(">g1\nMK\n")
        out = self.dry_run("annotate.smk", {
            "database_dir": str(self.db), "protein_fasta": str(packed),
            "output_dir": str(self.dir / "out"), "databases": ["kofam"],
        })
        self.assertIn("rule decompress_proteins:", out)
        self.assertIn(f"input: {self.dir}/out/genes/.input_proteins.faa", out)
        self.assertNotIn("input_proteins.faa", self.all_inputs(out))  # temporary, not a kept output
        plain = self.dir / "mag_y.faa"
        plain.write_text(">g1\nMV\n")
        out = self.dry_run("annotate.smk", {
            "database_dir": str(self.db), "output_dir": str(self.dir / "out2"), "databases": ["kofam"],
            "genomes": [{"name": "mag_z", "fasta": str(packed)}, {"name": "mag_y", "fasta": str(plain)}],
            "input_type": "protein",
        })
        self.assertEqual(out.count("rule decompress_proteins:"), 1)
        self.assertIn("out2/genes/.mag_z.input.faa", out)
        self.assertIn(f"input: {plain}", out)

    @staticmethod
    def all_inputs(out):
        block = re.split(r"^(?:local)?rule ", out, flags=re.M)
        line = next(part for part in block if part.startswith("all:")).split("input: ", 1)[1].split("\n", 1)[0]
        return set(line.split(", "))

    def test_manifest_lists_exactly_the_workflow_targets(self):
        from kolach.run import manifest
        from kolach.methods.dbcan import ASSETS
        from kolach.metabolism.modules import MODULES_CACHE

        (self.db / "dbcan").mkdir()
        for name in ASSETS:
            (self.db / "dbcan" / name).write_text("")
        (self.db / "graftm").mkdir()
        for name in (".download_complete", "manifest.json"):
            (self.db / "graftm" / name).write_text("{}")
        (self.db / MODULES_CACHE).write_text("{}")
        (self.db / "kegg_maps.json").write_text("{}")
        (self.db / "ko00001.json").write_text("{}")
        genome = self.dir / "bin1.fna"
        genome.write_text(">c1\nATG\n")
        second = self.dir / "bin2.fna"
        second.write_text(">c1\nATG\n")
        options = {"databases": ["kofam", "eggnog", "dbcan"], "add_specialisations": True, "write_matrices": True,
                   "dbcan_keep_raw": True, "add_pathways": True, "add_report": True}
        cases = {
            "single_protein": ({"protein_fasta": str(self.fasta)}, [{"name": "proteins", "fasta": str(self.fasta)}],
                               "protein"),
            "single_genome": ({"genome_fasta": str(genome)}, [{"name": "bin1", "fasta": str(genome)}], "genome"),
            "genomes": ({"genomes": [{"name": "bin1", "fasta": str(genome)}, {"name": "bin2", "fasta": str(second)}],
                         "input_type": "genome"},
                        [{"name": "bin1", "fasta": str(genome)}, {"name": "bin2", "fasta": str(second)}], "genome"),
        }
        for case, (inputs, genomes, input_type) in cases.items():
            for keep_tools in (False, True):
                with self.subTest(case=case, keep_tools=keep_tools):
                    config = {"database_dir": str(self.db), "output_dir": str(self.dir / case),
                              **options, "keep_tool_outputs": keep_tools, **inputs}
                    out = self.dry_run("annotate.smk", config)
                    targets = self.all_inputs(out)
                    recorded = manifest.output_records(config, genomes, input_type == "genome")
                    self.assertEqual({str(self.dir / case / name) for name in recorded}, targets)
                    report_rule = out.split("rule build_report:", 1)[1]
                    report_inputs = next(line for line in report_rule.splitlines() if line.startswith("    input:"))
                    for name in ("ko00001.json", MODULES_CACHE, "viewer.html", "dagre-0.8.5.min.js",
                                 "kolach_metabolic_pathways.tsv", "kolach_specialisations.tsv", "kolach_cazy_substrates.tsv",
                                 "metabolism/kolach_specialisation_metadata.json"):
                        self.assertIn(name, report_inputs)
                    self.assertIn(str(self.dir / case / "metabolism/kolach_graftm_markers.tsv"), report_inputs)

    def test_latest_deepkoala_release_is_a_rule_input(self):
        for release in ("202601", "202608"):
            (self.db / "deepkoala" / release).mkdir(parents=True)
            (self.db / "deepkoala" / release / "manifest.json").write_text("{}")
        out = self.dry_run("annotate.smk", {
            "database_dir": str(self.db), "protein_fasta": str(self.fasta),
            "output_dir": str(self.dir / "out"), "databases": ["deepkoala"], "deepkoala_release": "latest",
        })
        deepkoala = next(part for part in re.split(r"^(?:local)?rule ", out, flags=re.M)
                         if part.startswith("annotate_deepkoala:"))
        self.assertIn("deepkoala/202608/manifest.json", deepkoala)
        self.assertNotIn("202601", deepkoala)

    def test_single_genome_uses_step_first_paths_without_per_genome_subdirectory(self):
        out = self.dry_run("annotate.smk", {
            "database_dir": str(self.db), "protein_fasta": str(self.fasta),
            "output_dir": str(self.dir / "out"), "databases": ["kofam"],
        })
        self.assertIn("out/tools/kofam/annotations.tsv", out)
        self.assertNotIn("per_genome/", out)
        self.assertNotIn("combine_genomes", out)

    def test_download_kofam_eggnog_and_kegg(self):
        empty = self.dir / "empty_db"
        out = self.dry_run("download.smk", {"database_dir": str(empty), "databases": ["kofam", "eggnog"]})
        for rule in ("download_kofam", "download_eggnog", "download_kegg_hierarchy",
                     "download_kegg_modules", "kegg_modules.json", "download_kegg_maps", "kegg_maps.json"):
            self.assertIn(rule, out)

    def test_download_dbcan_and_kegg(self):
        out = self.dry_run("download.smk", {
            "database_dir": str(self.dir / "empty_db"), "databases": ["dbcan"],
        })
        for target in ("download_dbcan", "download_kegg_hierarchy", "manifest.json",
                       "CAZy.dmnd", "dbCAN.hmm", "dbCAN-sub.hmm", "fam-substrate-mapping.tsv"):
            self.assertIn(target, out)

    def test_refresh_kegg_replaces_the_files_and_keeps_them_on_failure(self):
        from tests.test_kegg_modules import flat_entry, module_record, write_fixture_cache

        cache = write_fixture_cache(self.db, {"M00001": module_record("K00001")})
        hierarchy = self.db / "ko00001.json"
        hierarchy.write_text(json.dumps({"name": "old", "children": []}))
        maps = self.db / "kegg_maps.json"
        maps.write_text(json.dumps({"version": 2, "source": "old", "maps": {"ko00010": {"entries": []}},
                                    "missing": [], "compounds": {}}))
        originals = cache.read_bytes(), hierarchy.read_bytes(), maps.read_bytes()
        env = {**os.environ, "PYTHONPATH": os.pathsep.join([str(self.dir), str(SRC)]),
               "XDG_CACHE_HOME": str(self.dir / "cache")}
        command = [sys.executable, "-m", "kolach.cli", "download", "-D", str(self.db), "-K"]

        def run(fake):
            (self.dir / "sitecustomize.py").write_text(fake)
            return subprocess.run(command, cwd=self.dir, capture_output=True, text=True, env=env)

        def fake(hierarchy_fails, modules_fail, maps_fail=None):
            maps_fail = modules_fail if maps_fail is None else maps_fail
            return ("import json\n"
                    "from pathlib import Path\n"
                    "from kolach.kegg import maps as kegg_maps, pathways\n"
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
                    "def fetch_maps(database_dir, force_download=False, verbose=True, kgml_dir=None):\n"
                    f"    if {maps_fail}:\n"
                    "        raise OSError('offline test: KEGG maps unavailable')\n"
                    "    cache = {'version': 2, 'source': 'new', 'maps': {'ko00020': {'entries': []}},\n"
                    "             'missing': [], 'compounds': {}}\n"
                    "    return kegg_maps.write_maps_cache(cache, Path(database_dir) / kegg_maps.MAPS_CACHE)\n"
                    "modules._fetch = fetch_modules\n"
                    "kegg_maps.download_kegg_maps = fetch_maps\n"
                    "pathways.download_atomic = fetch_hierarchy\n"
                    "modules.time.sleep = lambda seconds: None\n")

        listing, batch = "M00002\tNew module\n", flat_entry("M00002", "K00002")
        # Both refreshes fail: each is attempted and each old file is kept.
        failed = run(fake(True, True))
        output = failed.stdout + failed.stderr
        self.assertNotEqual(failed.returncode, 0, output)
        self.assertIn("KEGG hierarchy unavailable", output)
        self.assertIn("KEGG modules unavailable", output)
        self.assertEqual((cache.read_bytes(), hierarchy.read_bytes(), maps.read_bytes()), originals)

        # Only the hierarchy fails: the module cache is still refreshed.
        partial = run(fake(True, False))
        self.assertNotEqual(partial.returncode, 0, partial.stdout + partial.stderr)
        self.assertEqual(hierarchy.read_bytes(), originals[1])
        self.assertEqual(list(json.loads(cache.read_text())["modules"]), ["M00002"])
        # The map list comes from the hierarchy, so the map cache waits for it.
        self.assertEqual(maps.read_bytes(), originals[2])
        cache.write_bytes(originals[0])

        # Only the maps fail: the hierarchy and modules are refreshed, the old map cache is kept.
        maps_only = run(fake(False, False, maps_fail=True))
        self.assertNotEqual(maps_only.returncode, 0, maps_only.stdout + maps_only.stderr)
        self.assertIn("KEGG maps unavailable", maps_only.stdout + maps_only.stderr)
        self.assertEqual(maps.read_bytes(), originals[2])
        self.assertEqual(json.loads(hierarchy.read_text())["name"], "new")
        hierarchy.write_bytes(originals[1])
        cache.write_bytes(originals[0])

        refreshed = run(fake(False, False))
        self.assertEqual(refreshed.returncode, 0, refreshed.stdout + refreshed.stderr)
        self.assertEqual(list(json.loads(cache.read_text())["modules"]), ["M00002"])
        self.assertEqual(json.loads(hierarchy.read_text())["name"], "new")
        self.assertEqual(json.loads(maps.read_text())["source"], "new")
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
                                 "combine_genomes", "decompress_proteins", "download_kegg_hierarchy",
                                 "download_kegg_modules", "download_kegg_maps", "build_report", "build_genome_plot"})

    def test_annotate_add_genome_plot_single_and_multi_genome(self):
        from kolach.run import manifest

        genome1 = self.dir / "bin1.fna"
        genome1.write_text(">c1\nATGAAACCCGGGTTTTAA\n")
        genome2 = self.dir / "bin2.fna"
        genome2.write_text(">c1\nATGAAACCCGGGTTTTAA\n")
        (self.db / "ko00001.json").write_text("{}")

        # Single genome (also verify "None"/"" string coercion for optional paths)
        cfg1 = {
            "database_dir": str(self.db), "genome_fasta": str(genome1),
            "output_dir": str(self.dir / "out1"), "databases": ["kofam"], "add_genome_plot": True,
            "metadata": "None",
        }
        out1 = self.dry_run("annotate.smk", cfg1)
        self.assertIn("rule build_genome_plot:", out1)
        self.assertIn("visualizations/kolach_genome_plot.html", out1)
        recorded1 = manifest.output_records(cfg1, [{"name": "bin1", "fasta": str(genome1)}], True)
        self.assertEqual({str(self.dir / "out1" / name) for name in recorded1}, self.all_inputs(out1))

        # Multi genome
        cfg2 = {
            "database_dir": str(self.db), "output_dir": str(self.dir / "out2"), "databases": ["kofam"],
            "genomes": [{"name": "bin1", "fasta": str(genome1)}, {"name": "bin2", "fasta": str(genome2)}],
            "input_type": "genome", "add_genome_plot": True,
        }
        out2 = self.dry_run("annotate.smk", cfg2)
        self.assertIn("rule build_genome_plot:", out2)
        self.assertIn("genes/bin1.gff", out2)
        self.assertIn("genes/bin2.gff", out2)
        recorded2 = manifest.output_records(cfg2, cfg2["genomes"], True)
        self.assertEqual({str(self.dir / "out2" / name) for name in recorded2}, self.all_inputs(out2))

        # Protein FASTA with add_genome_plot fails in workflow.
        config_path = self.dir / "config_bad_plot.json"
        config_path.write_text(json.dumps({
            "database_dir": str(self.db), "protein_fasta": str(self.fasta),
            "output_dir": str(self.dir / "out_bad"), "databases": ["kofam"], "add_genome_plot": True,
        }))
        env = dict(os.environ, PYTHONPATH=os.pathsep.join(filter(None, [str(SRC), os.environ.get("PYTHONPATH")])))
        env["XDG_CACHE_HOME"] = str(self.dir / "cache")
        result = subprocess.run(
            ["snakemake", "-n", "-s", str(WORKFLOWS / "annotate.smk"), "--cores", "1",
             "--configfile", str(config_path), "--directory", str(self.dir)],
            capture_output=True, text=True, env=env)
        self.assertNotEqual(result.returncode, 0)
        combined_err = result.stdout + result.stderr
        self.assertIn("add_genome_plot requires nucleotide genome inputs", combined_err)
        self.assertIn("kolach plot-genome -a <output-dir> -F <genes.gff> [-c <contigs.fna>]", combined_err)

    def test_specialisations_require_dbcan(self):
        config_path = self.dir / "config.json"
        config_path.write_text(json.dumps({
            "database_dir": str(self.db), "protein_fasta": str(self.fasta),
            "output_dir": str(self.dir / "out"), "databases": ["kofam"], "add_specialisations": True,
        }))
        env = dict(os.environ, PYTHONPATH=os.pathsep.join(filter(None, [str(SRC), os.environ.get("PYTHONPATH")])))
        env["XDG_CACHE_HOME"] = str(self.dir / "cache")
        result = subprocess.run(
            ["snakemake", "-n", "-s", str(WORKFLOWS / "annotate.smk"), "--cores", "1",
             "--configfile", str(config_path), "--directory", str(self.dir)],
            capture_output=True, text=True, env=env)
        self.assertNotEqual(result.returncode, 0)
        self.assertIn("requires dbcan", result.stdout + result.stderr)


if __name__ == "__main__":
    unittest.main()
