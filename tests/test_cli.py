"""Tests for kolach.cli argument parsing and workflow handoff."""
import contextlib
import importlib.util
import io
import json
import os
from pathlib import Path
import subprocess
import sys
import tempfile
import unittest
from unittest import mock

from kolach import cli


_MANIFEST_PATCHES = []


def setUpModule():
    # annotate removes and writes kolach_run.json in --output-dir (default
    # ./kolach_output); tests that mock the workflow must not touch the cwd.
    # TestMultiGenomeAnnotate restores the real functions for its manifest test.
    for name in ("remove_run_manifest", "write_run_manifest"):
        patcher = mock.patch.object(cli, name)
        patcher.start()
        _MANIFEST_PATCHES.append(patcher)


def tearDownModule():
    for patcher in _MANIFEST_PATCHES:
        patcher.stop()


def parse(*argv):
    return cli.build_parser().parse_args(list(argv))


class TestParser(unittest.TestCase):
    def assert_rejected(self, *argv):
        with contextlib.redirect_stderr(io.StringIO()), self.assertRaises(SystemExit):
            parse(*argv)

    def test_positive_ints(self):
        base = ["annotate", "--protein-fasta", "p.faa", "--database-dir", "db"]
        for flag in ("--threads", "--batch-size"):
            for bad in ("0", "-2", "x"):
                self.assert_rejected(*base, flag, bad)
        args = parse(*base, "--threads", "8", "--batch-size", "32")
        self.assertEqual((args.threads, args.batch_size), (8, 32))

    def test_shared_integration_options_and_defaults(self):
        annotate = parse("annotate", "--protein-fasta", "p.faa", "--database-dir", "db")
        integrate = parse("integrate", "--output-file", "out.tsv")
        for args in (annotate, integrate):
            self.assertEqual(args.heuristic_bitscore_fraction, 0.75)
            self.assertEqual(args.heuristic_e_value, 1e-5)
            self.assertEqual(args.eggnog_min_bitscore, 60.0)
            self.assertEqual(args.eggnog_max_evalue, 1e-5)
            self.assertEqual(args.eggnog_filter_multi, "disambiguate")
            self.assertEqual(args.conflict_strategy, "multiple")
            self.assertFalse(args.add_pathways)
        self.assert_rejected("integrate", "--output-file", "o", "--heuristic-bitscore-fraction", "1.5")
        self.assert_rejected("annotate", "--protein-fasta", "p", "--database-dir", "d", "--eggnog-max-evalue", "-1")

    def test_integrate_add_pathways_requires_database_dir(self):
        with contextlib.redirect_stderr(io.StringIO()), self.assertRaises(SystemExit):
            cli.main(["integrate", "--output-file", "o.tsv", "--add-pathways"])

    def test_annotate_requires_exactly_one_input_fasta(self):
        self.assert_rejected("annotate", "--database-dir", "db")
        self.assert_rejected(
            "annotate", "--protein-fasta", "p.faa", "--genome-fasta", "g.fna", "--database-dir", "db",
        )
        args = parse("annotate", "--genome-fasta", "g.fna", "--database-dir", "db")
        self.assertEqual(args.genome_fasta, ["g.fna"])
        self.assertIsNone(args.protein_fasta)

    def test_every_cli_option_has_a_short_flag(self):
        parser = cli.build_parser()
        parsers = [("kolach", parser)]
        for action in parser._actions:
            if hasattr(action, "choices") and isinstance(action.choices, dict):
                parsers.extend(action.choices.items())
        for name, subparser in parsers:
            for action in subparser._actions:
                if not action.option_strings:
                    continue
                short = [opt for opt in action.option_strings if len(opt) == 2 and opt.startswith("-")]
                self.assertEqual(len(short), 1, f"{name}: {action.option_strings} missing short option")

        args = parse(
            "annotate", "-g", "genome.fna", "-D", "db", "-d", "kofam", "eggnog",
            "-o", "out", "-t", "8", "-C", "50", "-P", "-S", "-i", "mag1",
            "-x", "slurm", "-A", "ACCT", "-q", "cpu", "-j", "4",
        )
        self.assertEqual(args.genome_fasta, ["genome.fna"])
        self.assertEqual(args.database_dir, "db")
        self.assertEqual(args.databases, ["kofam", "eggnog"])
        self.assertEqual(args.output_dir, "out")
        self.assertEqual(args.threads, 8)
        self.assertEqual(args.prodigal_chunksize, 50)
        self.assertTrue(args.add_pathways)
        self.assertTrue(args.add_specialisations)
        self.assertEqual(args.genome_id, "mag1")
        self.assertEqual((args.executor, args.slurm_account, args.slurm_partition, args.jobs),
                         ("slurm", "ACCT", "cpu", 4))


class TestWorkflowConfig(unittest.TestCase):
    def test_annotate_config_is_typed_and_omits_unset_options(self):
        args = parse(
            "annotate", "--protein-fasta", "dir: with/odd,chars/p.faa", "--database-dir", "db",
            "--databases", "kofam", "eggnog", "--threads", "4", "--no-detail",
            "--deepkoala-release", "202608", "--eggnog-dmnd-block-size", "2.5",
        )
        config = cli.annotate_config(args)
        self.assertEqual(config["protein_fasta"], "dir: with/odd,chars/p.faa")
        self.assertEqual(config["databases"], ["kofam", "eggnog"])
        self.assertEqual(config["threads"], 4)
        self.assertIs(config["detail"], False)
        self.assertIs(config["skip_bitscore_heuristic"], False)
        self.assertEqual(config["deepkoala_release"], "202608")
        self.assertEqual(config["eggnog_dmnd_block_size"], 2.5)
        self.assertEqual(list(config)[-2:], ["protein_fasta", "eggnog_dmnd_block_size"])
        self.assertNotIn("eggnog_sensmode", config)
        self.assertNotIn("eggnog_temp_dir", config)
        self.assertEqual(json.loads(json.dumps(config)), config)

    def test_run_workflow_passes_configfile(self):
        seen = {}

        def fake_run(cmd):
            path = Path(cmd[cmd.index("--configfile") + 1])
            seen["cmd"] = cmd
            seen["config"] = json.loads(path.read_text(encoding="utf-8"))
            seen["path"] = path
            return mock.Mock(returncode=3)

        with mock.patch("shutil.which", return_value="/bin/snakemake"), \
                mock.patch("subprocess.run", fake_run):
            code = cli.run_workflow("annotate.smk", {"protein_fasta": "a: b", "threads": 2}, cores=2, debug=True)
        self.assertEqual(code, 3)
        self.assertEqual(seen["config"], {"protein_fasta": "a: b", "threads": 2,
                                          "kolach_quiet": False, "kolach_debug": True})
        self.assertNotIn("--config", seen["cmd"])
        self.assertEqual(seen["cmd"][seen["cmd"].index("--cores") + 1], "2")
        self.assertTrue(seen["cmd"][2].endswith("annotate.smk"))
        self.assertFalse(seen["path"].exists())

    def test_annotate_preflight_stops_before_workflow(self):
        # The KOfam search runs through pyhmmer, so its preflight is an import check.
        with mock.patch.dict("sys.modules", {"pyhmmer": None}), \
                mock.patch.object(cli, "run_workflow") as run, \
                contextlib.redirect_stderr(io.StringIO()) as err, \
                self.assertRaises(SystemExit) as exit_:
            cli.main(["annotate", "--protein-fasta", "p.faa", "--database-dir", "db", "--databases", "kofam"])
        self.assertEqual(exit_.exception.code, 1)
        self.assertIn("pyhmmer", err.getvalue())
        run.assert_not_called()

    def test_annotate_rejects_duplicate_fasta_ids_before_workflow(self):
        with tempfile.TemporaryDirectory() as tmp:
            fasta = Path(tmp) / "p.faa"
            fasta.write_text(">g1 a\nM\n>g2\nM\n>g1 b\nM\n")
            with mock.patch.object(cli, "check_annotation_dependencies"), \
                    mock.patch.object(cli, "run_workflow") as run, \
                    contextlib.redirect_stderr(io.StringIO()) as err, \
                    self.assertRaises(SystemExit) as exit_:
                cli.main(["annotate", "--protein-fasta", str(fasta), "--database-dir", "db",
                          "--databases", "eggnog"])
        self.assertEqual(exit_.exception.code, 1)
        self.assertIn("1 duplicate gene ID(s): g1", err.getvalue())
        run.assert_not_called()

    def test_annotation_specialisations_require_a_valid_offline_module_cache(self):
        from tests.test_kegg_modules import module_record, write_fixture_cache

        with tempfile.TemporaryDirectory() as tmp, \
                mock.patch.object(cli, "check_annotation_dependencies"), \
                mock.patch("kolach.analysis.integrate.read_fasta_ids", return_value=["g1"]), \
                mock.patch.object(cli, "run_workflow", return_value=0) as run:
            base = ["annotate", "-p", "p.faa", "-D", tmp, "-d", "kofam"]
            with contextlib.redirect_stderr(io.StringIO()) as err, self.assertRaises(SystemExit):
                cli.main([*base, "-W"])
            self.assertIn("require --add-specialisations", err.getvalue())
            for content in (None, "invalid JSON"):
                with self.subTest(content=content):
                    if content is not None:
                        (Path(tmp) / "kegg_modules.json").write_text(content)
                    with contextlib.redirect_stderr(io.StringIO()) as err, self.assertRaises(SystemExit):
                        cli.main([*base, "-S"])
                    self.assertIn("kolach download --databases dbcan graftm", err.getvalue())
                    run.assert_not_called()
            write_fixture_cache(Path(tmp), {"M00001": module_record("K00001")})
            with contextlib.redirect_stderr(io.StringIO()):
                cli.main([*base, "-S", "-U", "-W"])
            config = run.call_args.args[1]
            self.assertIs(config["include_signature"], True)
            self.assertIs(config["write_matrices"], True)

    def test_annotate_config_with_genome_fasta(self):
        args = parse(
            "annotate", "--genome-fasta", "bins/mag_01.fna.gz", "--database-dir", "db",
            "--databases", "kofam", "--add-specialisations", "--prodigal-chunksize", "50",
        )
        config = cli.annotate_config(args)
        self.assertEqual(config["genome_fasta"], "bins/mag_01.fna.gz")
        self.assertEqual(config["prodigal_chunksize"], 50)
        self.assertNotIn("protein_fasta", config)
        self.assertEqual(config["genome_id"], "mag_01")
        self.assertIn("dbcan", config["databases"])

    def test_annotate_genome_preflight_checks_pyrodigal_and_duplicate_contigs(self):
        with mock.patch.dict("sys.modules", {"pyrodigal": None}), \
                mock.patch.object(cli, "run_workflow") as run, \
                contextlib.redirect_stderr(io.StringIO()) as err, \
                self.assertRaises(SystemExit) as exit_:
            cli.main(["annotate", "--genome-fasta", "g.fna", "--database-dir", "db", "--databases", "kofam"])
        self.assertEqual(exit_.exception.code, 1)
        self.assertIn("pyrodigal", err.getvalue())
        run.assert_not_called()

        with tempfile.TemporaryDirectory() as tmp:
            genome = Path(tmp) / "g.fna"
            genome.write_text(">c1\nATG\n>c1\nATG\n")
            with mock.patch.object(cli, "check_annotation_dependencies"), \
                    mock.patch.object(cli, "run_workflow") as run, \
                    contextlib.redirect_stderr(io.StringIO()) as err, \
                    self.assertRaises(SystemExit) as exit_:
                cli.main(["annotate", "--genome-fasta", str(genome), "--database-dir", "db",
                          "--databases", "kofam"])
        self.assertEqual(exit_.exception.code, 1)
        self.assertIn("1 duplicate gene ID(s): c1", err.getvalue())
        run.assert_not_called()

        with tempfile.TemporaryDirectory() as tmp:
            genome = Path(tmp) / "empty.fna"
            genome.write_text("")
            with mock.patch.object(cli, "check_annotation_dependencies"), \
                    mock.patch.object(cli, "run_workflow") as run, \
                    contextlib.redirect_stderr(io.StringIO()) as err, \
                    self.assertRaises(SystemExit):
                cli.main(["annotate", "--genome-fasta", str(genome), "--database-dir", "db",
                          "--databases", "kofam"])
        self.assertIn("contains no sequences", err.getvalue())
        run.assert_not_called()


class TestMultiGenomeAnnotate(unittest.TestCase):
    def setUp(self):
        self.tmp = tempfile.TemporaryDirectory()
        self.dir = Path(self.tmp.name)
        self.bins = self.dir / "bins"
        self.bins.mkdir()
        (self.bins / "mag_a.faa").write_text(">g1\nMK\n>g2\nMV\n")
        (self.bins / "mag_b.faa").write_text(">g1\nMQ\n")

    def tearDown(self):
        self.tmp.cleanup()

    def test_several_fastas_become_named_genomes(self):
        args = parse("annotate", "-p", str(self.bins / "mag_a.faa"), str(self.bins / "mag_b.faa"),
                     "-D", "db", "-d", "kofam", "-S")
        config = cli.annotate_config(args)
        self.assertEqual(config["genomes"], [{"name": "mag_a", "fasta": str(self.bins / "mag_a.faa")},
                                             {"name": "mag_b", "fasta": str(self.bins / "mag_b.faa")}])
        self.assertEqual(config["input_type"], "protein")
        self.assertNotIn("protein_fasta", config)
        self.assertNotIn("genome_id", config)
        self.assertEqual(json.loads(json.dumps(config)), config)

    def test_repeated_input_option_adds_files(self):
        args = parse("annotate", "-p", str(self.bins / "mag_a.faa"), "-p", str(self.bins / "mag_b.faa"), "-D", "db")
        self.assertEqual(args.protein_fasta, [str(self.bins / "mag_a.faa"), str(self.bins / "mag_b.faa")])

    def test_directory_input_and_single_file_directory(self):
        config = cli.annotate_config(parse("annotate", "-g", str(self.bins), "-D", "db", "-d", "kofam"))
        self.assertEqual([genome["name"] for genome in config["genomes"]], ["mag_a", "mag_b"])
        self.assertEqual(config["input_type"], "genome")
        single = self.dir / "single"
        single.mkdir()
        (single / "only.fna").write_text(">c\nATG\n")
        config = cli.annotate_config(parse("annotate", "-g", str(single), "-D", "db", "-d", "kofam", "-S"))
        self.assertEqual(config["genome_fasta"], str(single / "only.fna"))
        self.assertEqual(config["genome_id"], "only")
        self.assertNotIn("genomes", config)

    def run_main(self, *argv):
        with mock.patch.object(cli, "check_annotation_dependencies"), \
                mock.patch.object(cli, "run_workflow", return_value=0) as run, \
                contextlib.redirect_stderr(io.StringIO()) as err:
            try:
                cli.main(["annotate", *argv])
                code = 0
            except SystemExit as exit_:
                code = exit_.code
        return code, err.getvalue(), run

    def test_genome_id_is_rejected_with_several_genomes(self):
        code, err, run = self.run_main("-p", str(self.bins), "-D", "db", "-d", "kofam", "-S", "-i", "x")
        self.assertEqual(code, 2)
        self.assertIn("applies to a single input FASTA", err)
        run.assert_not_called()

    def test_gene_genome_map_option_is_gone(self):
        # Each FASTA is one genome: no subcommand accepts a gene-genome map.
        parser = cli.build_parser()
        for command in ("annotate", "specialise", "report", "plot-genome", "compare"):
            subparser = parser._subparsers._group_actions[0].choices[command]
            options = {flag for action in subparser._actions for flag in action.option_strings}
            self.assertNotIn("--gene-genome-map", options, command)
            self.assertNotIn("-G", options, command)

    def test_preflight_rejects_unusable_genome_sets(self):
        (self.bins / "mag_a.fna").write_text(">c\nATG\n")
        code, err, run = self.run_main("-p", str(self.bins), "-D", "db", "-d", "kofam")
        self.assertEqual(code, 2)
        self.assertIn("give the genome name 'mag_a'", err)
        (self.bins / "mag_a.fna").unlink()
        (self.bins / "mag_c.faa").write_text("")
        code, err, run = self.run_main("-p", str(self.bins), "-D", "db", "-d", "kofam")
        self.assertEqual(code, 1)
        self.assertIn("mag_c.faa' contains no sequences", err)
        (self.bins / "mag_c.faa").unlink()
        (self.bins / "mag.faa").write_text(">a__g1\nM\n")
        (self.bins / "mag__a.faa").write_text(">g1\nM\n")
        code, err, run = self.run_main("-p", str(self.bins), "-D", "db", "-d", "kofam")
        self.assertEqual(code, 1)
        self.assertIn("both become 'mag__a__g1'", err)
        run.assert_not_called()

    def test_successful_run_writes_manifest_and_failed_run_removes_it(self):
        from kolach.run import manifest as manifest_module

        restore = mock.patch.multiple(cli, remove_run_manifest=manifest_module.remove_run_manifest,
                                      write_run_manifest=manifest_module.write_run_manifest)
        restore.start()
        self.addCleanup(restore.stop)
        db = self.dir / "db"
        (db / "kofam").mkdir(parents=True)
        (db / "kofam" / "ko_list").write_text("knum\tthreshold\n")
        (db / "kofam" / "profiles.hmm").write_text("HMMER3/f\n")
        (db / "kofam" / "manifest.json").write_text('{"downloads": {"ko_list.gz": {"sha256": "abc"}}}')
        out = self.dir / "out"
        annotation = "annotations/kolach_annotations.tsv"
        (out / annotation).parent.mkdir(parents=True)
        (out / annotation).write_text("gene_id\tgenome\tsource_gene_id\taccepted_ko\nmag_a__g1\tmag_a\tg1\tK00001\n")
        (out / "eggnog_annotations.tsv").write_text("left over from an earlier run\n")
        code, err, run = self.run_main("-p", str(self.bins), "-D", str(db), "-d", "kofam", "-o", str(out),
                                       "--keep-tool-outputs")
        self.assertEqual(code, 0, err)
        manifest = json.loads((out / "kolach_run.json").read_text())
        self.assertEqual(manifest["kolach_version"], cli.package_version())
        self.assertEqual(manifest["input_type"], "protein")
        self.assertEqual([item["genome"] for item in manifest["inputs"]], ["mag_a", "mag_b"])
        import hashlib

        self.assertEqual(manifest["inputs"][0]["sha256"],
                         hashlib.sha256((self.bins / "mag_a.faa").read_bytes()).hexdigest())
        kofam = manifest["databases"]["kofam"]
        self.assertEqual(kofam["download_manifest"], {"downloads": {"ko_list.gz": {"sha256": "abc"}}})
        self.assertIn("sha256", kofam["ko_list"])
        self.assertNotIn("sha256", kofam["profiles"])  # large files: size and mtime only
        outputs = manifest["outputs"]
        self.assertEqual(outputs[annotation]["sha256"], hashlib.sha256((out / annotation).read_bytes()).hexdigest())
        self.assertIsNone(outputs["tools/kofam/mag_b.tsv"])
        self.assertNotIn("tools/eggnog/mag_a.tsv", outputs)
        self.assertEqual(manifest["settings"]["databases"], ["kofam"])
        self.assertNotIn("genomes", manifest["settings"])
        self.assertIn("pyhmmer", manifest["tools"]["packages"])

        with mock.patch.object(cli, "check_annotation_dependencies"), \
                mock.patch.object(cli, "run_workflow", return_value=1), \
                contextlib.redirect_stderr(io.StringIO()), self.assertRaises(SystemExit):
            cli.main(["annotate", "-p", str(self.bins), "-D", str(db), "-d", "kofam", "-o", str(out)])
        self.assertFalse((out / "kolach_run.json").exists())


class TestDatabaseDetection(unittest.TestCase):
    @staticmethod
    def make_db(root, names):
        from kolach.methods.dbcan import ASSETS

        files = {
            "kofam": ["kofam/profiles.hmm", "kofam/ko_list"],
            "eggnog": ["eggnog/.download_complete", "eggnog/eggnog.db", "eggnog/eggnog.taxa.db",
                       "eggnog/eggnog_proteins.dmnd"],
            "deepkoala": ["deepkoala/202608/manifest.json"],
            "dbcan": [f"dbcan/{name}" for name in ASSETS],
            "graftm": ["graftm/.download_complete"],
        }
        for name in names:
            for rel in files[name]:
                path = Path(root) / rel
                path.parent.mkdir(parents=True, exist_ok=True)
                path.write_bytes(b"fixture")

    def test_downloaded_databases_finds_complete_downloads_only(self):
        with tempfile.TemporaryDirectory() as tmp:
            self.assertEqual(cli.downloaded_databases(tmp), [])
            self.assertEqual(cli.downloaded_databases(Path(tmp) / "missing"), [])
            self.make_db(tmp, ["dbcan", "deepkoala", "eggnog", "kofam", "graftm"])
            self.assertEqual(cli.downloaded_databases(tmp), ["kofam", "eggnog", "deepkoala", "dbcan"])
        with tempfile.TemporaryDirectory() as tmp:
            # Partial downloads are not picked up: kofam without ko_list, dbCAN
            # without its assets, a DeepKOALA directory with no release.
            (Path(tmp) / "kofam").mkdir()
            (Path(tmp) / "kofam" / "profiles.hmm").touch()
            (Path(tmp) / "dbcan").mkdir()
            (Path(tmp) / "dbcan" / "CAZy.dmnd").touch()
            (Path(tmp) / "deepkoala" / "resources").mkdir(parents=True)
            self.make_db(tmp, ["eggnog"])
            self.assertEqual(cli.downloaded_databases(tmp), ["eggnog"])

    def test_detection_follows_deepkoala_release_and_eggnog_mode(self):
        with tempfile.TemporaryDirectory() as tmp:
            self.make_db(tmp, ["deepkoala", "eggnog"])
            self.assertEqual(cli.downloaded_databases(tmp), ["eggnog", "deepkoala"])
            # An interrupted newer download leaves an empty release directory,
            # which "latest" would pick.
            (Path(tmp) / "deepkoala" / "202701").mkdir()
            self.assertEqual(cli.downloaded_databases(tmp), ["eggnog"])
            self.assertEqual(cli.downloaded_databases(tmp, deepkoala_release="202608"), ["eggnog", "deepkoala"])
            self.assertEqual(cli.downloaded_databases(tmp, deepkoala_release="202501"), ["eggnog"])
            # The default eggNOG download has no MMseqs database.
            self.assertEqual(cli.downloaded_databases(tmp, "202608", eggnog_mode="mmseqs"), ["deepkoala"])
            for suffix in ("", ".index", ".dbtype", "_h", "_h.index", "_h.dbtype"):
                (Path(tmp) / "eggnog" / f"eggnog.db.mmseqs{suffix}").write_text("fixture")
            self.assertEqual(cli.downloaded_databases(tmp, "202608", eggnog_mode="mmseqs"), ["eggnog", "deepkoala"])

    def test_validate_and_run_share_one_sheet_snapshot(self):
        with tempfile.TemporaryDirectory() as tmp:
            fasta = Path(tmp) / "sample.faa"
            fasta.write_text(">g1\nMK\n")
            sheet = Path(tmp) / "sheet.tsv"
            sheet.write_text("genome\tprotein_fasta\nfrom_sheet\tsample.faa\n")
            with mock.patch("kolach.run.config.load_genome_sheet", wraps=cli.load_genome_sheet) as read, \
                    mock.patch.object(cli, "check_annotation_dependencies"), \
                    mock.patch.object(cli, "run_workflow", return_value=0) as run:
                cli.main(["annotate", "-Z", str(sheet), "-D", tmp, "-d", "kofam", "--dry-run"])
            read.assert_called_once_with(str(sheet))
            self.assertEqual(run.call_args.args[1]["genome_id"], "from_sheet")

    def test_annotate_defaults_to_downloaded_databases(self):
        with tempfile.TemporaryDirectory() as tmp:
            self.make_db(tmp, ["kofam", "dbcan"])
            args = ["annotate", "--protein-fasta", "p.faa", "--database-dir", tmp]
            self.assertEqual(cli.annotate_config(parse(*args))["databases"], ["kofam", "dbcan"])
            # An explicit --databases still wins.
            self.assertEqual(cli.annotate_config(parse(*args, "-d", "kofam"))["databases"], ["kofam"])
            with mock.patch.object(cli, "check_annotation_dependencies") as deps, \
                    mock.patch("kolach.analysis.integrate.read_fasta_ids", return_value=["g1"]), \
                    mock.patch.object(cli, "run_workflow", return_value=0) as run, \
                    contextlib.redirect_stderr(io.StringIO()) as err:
                cli.main(args)
            self.assertEqual(run.call_args.args[1]["databases"], ["kofam", "dbcan"])
            self.assertEqual(deps.call_args.args[0], ["kofam", "dbcan"])
            self.assertIn("using downloaded databases: kofam dbcan", err.getvalue())

    def test_annotate_without_downloaded_databases_is_rejected(self):
        with tempfile.TemporaryDirectory() as tmp, \
                mock.patch.object(cli, "run_workflow") as run, \
                contextlib.redirect_stderr(io.StringIO()) as err, \
                self.assertRaises(SystemExit):
            cli.main(["annotate", "--protein-fasta", "p.faa", "--database-dir", tmp])
        self.assertIn("no annotation databases found", err.getvalue())
        run.assert_not_called()


class TestSlurmExecutor(unittest.TestCase):
    BASE = ["annotate", "--protein-fasta", "p.faa", "--database-dir", "db", "--databases", "kofam"]

    def run_main(self, argv):
        """Run cli.main with the workflow mocked; return (run_workflow mock, stderr)."""
        with mock.patch.object(cli, "check_annotation_dependencies"), \
                mock.patch("kolach.analysis.integrate.read_fasta_ids", return_value=["g1"]), \
                mock.patch.object(cli, "run_workflow", return_value=0) as run, \
                contextlib.redirect_stderr(io.StringIO()) as err:
            cli.main(argv)
        return run, err.getvalue()

    def assert_main_rejected(self, argv, message):
        with mock.patch.object(cli, "run_workflow") as run, \
                contextlib.redirect_stderr(io.StringIO()) as err, self.assertRaises(SystemExit):
            cli.main(argv)
        self.assertIn(message, err.getvalue())
        run.assert_not_called()

    def test_local_is_default_and_unchanged(self):
        run, _ = self.run_main(self.BASE + ["--threads", "3"])
        self.assertEqual(run.call_args.kwargs["slurm_args"], None)
        self.assertEqual(run.call_args.kwargs["cores"], 3)

    def test_slurm_requires_account(self):
        self.assert_main_rejected(self.BASE + ["--executor", "slurm"], "requires --slurm-account")

    def test_slurm_options_require_slurm_executor(self):
        self.assert_main_rejected(self.BASE + ["--slurm-account", "A"], "require(s) --executor slurm")
        self.assert_main_rejected(["download", "--database-dir", "db", "--databases", "kofam",
                                   "--slurm-partition", "p"], "require(s) --executor slurm")

    def test_slurm_profile_must_contain_config(self):
        with tempfile.TemporaryDirectory() as tmp:
            self.assert_main_rejected(self.BASE + ["--executor", "slurm", "--slurm-account", "A",
                                                   "--slurm-profile", tmp], "containing config.yaml")

    def test_annotate_slurm_arguments(self):
        run, _ = self.run_main(self.BASE + ["--executor", "slurm", "--slurm-account", "PDS0325",
                                            "--slurm-partition", "cpu", "--jobs", "4", "--threads", "2",
                                            "--output-dir", "out"])
        args = run.call_args.kwargs["slurm_args"]
        self.assertEqual(args[:4], ["--executor", "slurm", "--jobs", "4"])
        self.assertEqual(Path(args[args.index("--workflow-profile") + 1]), cli.SLURM_PROFILE)
        self.assertTrue((cli.SLURM_PROFILE / "config.yaml").is_file())
        # Quoted so Snakemake, which evaluates resource values as Python, keeps them literal.
        self.assertEqual(args[args.index("--default-resources") + 1:],
                         ["slurm_account='PDS0325'", "slurm_partition='cpu'"])
        self.assertEqual(run.call_args.kwargs["cores"], 2)
        self.assertEqual(run.call_args.kwargs["config_dir"], Path("out") / ".kolach")

    def test_download_refresh_kegg_force_runs_only_the_kegg_rules(self):
        with mock.patch.object(cli, "run_workflow", return_value=0) as run:
            cli.main(["download", "--database-dir", "db", "--refresh-kegg"])
        self.assertEqual(run.call_args.kwargs["extra_args"],
                         ["--rerun-triggers", "mtime", "--forcerun", "download_kegg_hierarchy",
                          "download_kegg_modules", "download_kegg_maps", "--keep-going"])
        config = run.call_args.args[1]
        self.assertEqual((config["databases"], config["refresh_kegg"]), ([], True))
        with mock.patch.object(cli, "run_workflow", return_value=0) as run:
            cli.main(["download", "--database-dir", "db", "--databases", "kofam"])
        self.assertEqual(run.call_args.kwargs["extra_args"], ["--rerun-triggers", "mtime"])
        self.assertFalse(run.call_args.args[1]["refresh_kegg"])
        self.assert_main_rejected(["download", "--database-dir", "db"],
                                  "--databases is required unless --refresh-kegg")

    def test_download_slurm_arguments(self):
        with mock.patch.object(cli, "run_workflow", return_value=0) as run:
            cli.main(["download", "--database-dir", "db", "--databases", "kofam", "eggnog",
                      "--executor", "slurm", "--slurm-account", "A"])
        self.assertIn("slurm_account='A'", run.call_args.kwargs["slurm_args"])
        self.assertEqual(run.call_args.kwargs["config_dir"], Path("db") / ".kolach")
        self.assertEqual(run.call_args.kwargs["cores"], 1)

    def test_user_profile_replaces_bundled(self):
        with tempfile.TemporaryDirectory() as tmp:
            (Path(tmp) / "config.yaml").write_text("set-threads: {}\n")
            run, _ = self.run_main(self.BASE + ["--executor", "slurm", "--slurm-account", "A", "--slurm-profile", tmp])
        args = run.call_args.kwargs["slurm_args"]
        self.assertEqual(args[args.index("--workflow-profile") + 1], str(Path(tmp).resolve()))

    def test_deepkoala_gpu_only_with_cuda_on_slurm(self):
        slurm = ["--executor", "slurm", "--slurm-account", "A", "--slurm-partition", "cpu"]
        cases = [
            (["--databases", "deepkoala", "--device", "cuda", *slurm, "--slurm-gpu-partition", "gpu"],
             {"gpu": 1, "slurm_partition": "gpu"}),
            (["--databases", "deepkoala", "--device", "cuda", *slurm], {"gpu": 1, "slurm_partition": "cpu"}),
            (["--databases", "deepkoala", "--device", "auto", *slurm], None),
            (["--databases", "kofam", "--device", "cuda", *slurm], None),
            (["--databases", "deepkoala", "--device", "cuda"], None),
        ]
        for extra, expected in cases:
            with self.subTest(extra=extra):
                config = cli.annotate_config(parse(*self.BASE, *extra))
                self.assertEqual(config.get("deepkoala_resources"), expected)

    def test_slurm_values_stay_literal_strings(self):
        for value in ("all", "None", "0123", "1e3", "a'b"):
            args = parse(*self.BASE, "--executor", "slurm", "--slurm-account", value, "--slurm-partition", value)
            resources = dict(item.split("=", 1) for item in cli.slurm_arguments(args)[7:])
            self.assertEqual(eval(resources["slurm_account"]), value)
            self.assertEqual(eval(resources["slurm_partition"]), value)

    def test_user_profile_default_resources_are_kept(self):
        for body in ("default-resources:\n  mem_mb: 5000\n  slurm_extra: \"'--mail-type=NONE'\"\n  slurm_account: x\n",
                     "default-resources:\n  - mem_mb=5000\n  - \"slurm_extra='--mail-type=NONE'\"\n"):
            with self.subTest(body=body), tempfile.TemporaryDirectory() as tmp:
                (Path(tmp) / "config.yaml").write_text(body)
                args = parse(*self.BASE, "--executor", "slurm", "--slurm-account", "A", "--slurm-profile", tmp)
                slurm_args = cli.slurm_arguments(args)
                resources = slurm_args[slurm_args.index("--default-resources") + 1:]
                # The profile's defaults survive; --slurm-account wins over its account.
                self.assertEqual(resources, ["mem_mb=5000", "slurm_extra='--mail-type=NONE'", "slurm_account='A'"])

    @unittest.skipUnless(importlib.util.find_spec("snakemake_executor_plugin_slurm"), "Slurm plugin not installed")
    def test_profile_slurm_extra_with_managed_option_is_rejected(self):
        # The plugin only rejects these at submission, and the controller then hangs.
        bodies = [
            "default-resources:\n  slurm_extra: \"'--comment=x'\"\n",
            "set-resources:\n  annotate_kofam:\n    slurm_extra: \"'--qos=debug'\"\n",
            "set-resources:\n  - \"annotate_kofam:slurm_extra='--mem=4G'\"\n",
        ]
        for body in bodies:
            with self.subTest(body=body), tempfile.TemporaryDirectory() as tmp:
                (Path(tmp) / "config.yaml").write_text(body)
                self.assert_main_rejected(self.BASE + ["--executor", "slurm", "--slurm-account", "A",
                                                       "--slurm-profile", tmp], "which the Slurm executor manages")
        with tempfile.TemporaryDirectory() as tmp:
            (Path(tmp) / "config.yaml").write_text("default-resources:\n  slurm_extra: \"'--mail-type=NONE'\"\n")
            run, _ = self.run_main(self.BASE + ["--executor", "slurm", "--slurm-account", "A", "--slurm-profile", tmp])
            self.assertIn("slurm_extra='--mail-type=NONE'", run.call_args.kwargs["slurm_args"])

    def test_malformed_profile_is_rejected(self):
        for body in ("- just\n- a list\n", "default-resources:\n  - mem_mb\n", "a: [unclosed\n"):
            with self.subTest(body=body), tempfile.TemporaryDirectory() as tmp:
                (Path(tmp) / "config.yaml").write_text(body)
                self.assert_main_rejected(self.BASE + ["--executor", "slurm", "--slurm-account", "A",
                                                       "--slurm-profile", tmp], "invalid Slurm profile")

    def test_bundled_profile_has_no_default_resources(self):
        self.assertEqual(cli.profile_default_resources(cli.SLURM_PROFILE), {})

    def test_jobs_and_gpu_partition_need_their_context(self):
        self.assert_main_rejected(self.BASE + ["--jobs", "4"], "require(s) --executor slurm")
        slurm = ["--executor", "slurm", "--slurm-account", "A", "--slurm-gpu-partition", "gpu"]
        self.assert_main_rejected(self.BASE + ["--databases", "deepkoala", *slurm], "requires --device cuda")
        self.assert_main_rejected(self.BASE + ["--databases", "kofam", "--device", "cuda", *slurm],
                                  "requires --device cuda")

    def test_download_slurm_resolves_deepkoala_release_once(self):
        with mock.patch.object(cli, "run_workflow", return_value=0) as run, \
                mock.patch("kolach.methods.deepkoala.resolve_release", return_value="202608") as resolve:
            cli.main(["download", "--database-dir", "db", "--databases", "deepkoala",
                      "--executor", "slurm", "--slurm-account", "A"])
        resolve.assert_called_once_with("latest")
        config = run.call_args.args[1]
        self.assertEqual((config["deepkoala_release"], config["deepkoala_release_resolved"]), ("202608", True))
        with mock.patch.object(cli, "run_workflow", return_value=0) as run, \
                mock.patch("kolach.methods.deepkoala.resolve_release") as resolve:
            cli.main(["download", "--database-dir", "db", "--databases", "deepkoala"])
        resolve.assert_not_called()
        self.assertNotIn("deepkoala_release_resolved", run.call_args.args[1])

    def test_run_workflow_slurm_uses_unique_shared_configfile(self):
        seen = {}

        def fake_controller(cmd):
            path = Path(cmd[cmd.index("--configfile") + 1])
            seen.update(cmd=cmd, path=path, config=json.loads(path.read_text()))
            return 0

        with tempfile.TemporaryDirectory() as tmp, \
                mock.patch("shutil.which", return_value="/bin/snakemake"), \
                mock.patch("kolach.run.workflow.run_controller", fake_controller):
            config_dir = Path(tmp) / "out" / ".kolach"
            slurm_args = ["--executor", "slurm", "--jobs", "2", "--default-resources", "slurm_account='A'"]
            code = cli.run_workflow("annotate.smk", {"threads": 2}, cores=3, slurm_args=slurm_args,
                                    config_dir=config_dir)
            first = seen["path"]
            cli.run_workflow("annotate.smk", {"threads": 2}, cores=3, slurm_args=slurm_args,
                             config_dir=config_dir, quiet=True)
            self.assertEqual(code, 0)
            self.assertEqual(first.parent, config_dir.resolve())
            self.assertTrue(first.name.startswith("annotate_config_"))
            self.assertNotEqual(first, seen["path"])  # per-run name: a second run cannot overwrite it
            self.assertEqual(seen["config"], {"threads": 2, "kolach_quiet": True, "kolach_debug": False})
            self.assertEqual(list(config_dir.iterdir()), [])  # removed once Snakemake returns
        cmd = seen["cmd"]
        self.assertNotIn("--cores", cmd)
        self.assertEqual(cmd[cmd.index("--local-cores") + 1], "3")
        # The configfile must follow the nargs='+' --default-resources values as its own flag.
        self.assertLess(cmd.index("slurm_account='A'"), cmd.index("--configfile"))

    def test_controller_turns_sigterm_into_sigint(self):
        # Snakemake cancels its Slurm jobs and unlocks on SIGINT but not on SIGTERM.
        child = ("import signal, sys, time\n"
                 "signal.signal(signal.SIGINT, lambda *a: sys.exit(42))\n"
                 "print('ready', flush=True)\n"
                 "time.sleep(30)\n")
        script = ("import os, signal, subprocess, sys, threading, time\n"
                  "from kolach import cli\n"
                  "threading.Timer(2, lambda: os.kill(os.getpid(), signal.SIGTERM)).start()\n"
                  f"sys.exit(cli.run_controller([sys.executable, '-c', {child!r}]))\n")
        env = dict(os.environ, PYTHONPATH=str(Path(cli.__file__).parents[1]))
        result = subprocess.run([sys.executable, "-c", script], capture_output=True, text=True, env=env, timeout=60)
        self.assertEqual(result.returncode, 42, result.stderr)


class TestNewCliFeatures(unittest.TestCase):
    def test_dry_run_download_and_annotate_skip_manifest(self):
        with mock.patch.object(cli, "run_workflow", return_value=0) as run:
            cli.main(["download", "-D", "db", "-d", "kofam", "-n"])
        self.assertIn("-n", run.call_args.kwargs["extra_args"])

        from kolach.run import manifest as manifest_module

        with tempfile.TemporaryDirectory() as tmp:
            out = Path(tmp) / "out"
            out.mkdir()
            existing = out / "kolach_run.json"
            existing.write_text('{"keep": true}\n')
            fasta = Path(tmp) / "p.faa"
            fasta.write_text(">g1\nMK\n")
            with mock.patch.multiple(cli, remove_run_manifest=manifest_module.remove_run_manifest,
                                     write_run_manifest=manifest_module.write_run_manifest), \
                    mock.patch.object(cli, "check_annotation_dependencies"), \
                    mock.patch.object(cli, "run_workflow", return_value=0) as run, \
                    contextlib.redirect_stderr(io.StringIO()) as err:
                cli.main(["annotate", "-p", str(fasta), "-D", "db", "-d", "kofam", "-o", str(out), "-N"])
            self.assertEqual(list(run.call_args.kwargs["extra_args"]), ["-n"])
            self.assertEqual(json.loads(existing.read_text()), {"keep": True})
            self.assertNotIn("QC summary", err.getvalue())

    def test_qc_summary_printed_and_embedded_in_manifest(self):
        from kolach.run import manifest as manifest_module
        from kolach.run.summary import compute_qc_summary, format_qc_summary

        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            db = root / "db"
            (db / "kofam").mkdir(parents=True)
            (db / "kofam" / "ko_list").write_text("knum\tthreshold\n")
            (db / "kofam" / "profiles.hmm").write_text("HMMER3/f\n")
            fasta = root / "p.faa"
            fasta.write_text(">g1\nMK\n>g2\nMV\n>g3\nMQ\n")
            out = root / "out"
            (out / "annotations").mkdir(parents=True)
            (out / "metabolism").mkdir(parents=True)
            (out / "annotations" / "kolach_annotations.tsv").write_text(
                "gene_id\taccepted_ko\tconsensus_level\n"
                "g1\tK00001\tunanimous\n"
                "g2\tK00002\tsingle_tool\n"
                "g3\t-\tunannotated\n"
            )
            (out / "metabolism" / "kolach_kegg_modules.tsv").write_text(
                "genome\tmodule_id\tcalled\nbin1\tM00001\tTrue\nbin1\tM00002\tFalse\n"
            )
            (out / "metabolism" / "kolach_metabolic_pathways.tsv").write_text(
                "genome\tpathway\tcalled\nbin1\tp1\tTrue\nbin1\tp2\tTrue\n"
            )
            (out / "metabolism" / "kolach_cazy_substrates.tsv").write_text(
                "genome\tsubstrate\tcalled\nbin1\tcellulose\tTrue\n"
            )
            summary = compute_qc_summary(out)
            self.assertEqual(summary["total_genes"], 3)
            self.assertEqual(summary["annotated_genes"], 2)
            self.assertAlmostEqual(summary["annotated_pct"], 66.67)
            self.assertEqual(summary["consensus_levels"], {"unanimous": 1, "single_tool": 1, "unannotated": 1})
            self.assertEqual(summary["called_kegg_modules"], 1)
            self.assertEqual(summary["called_emerge_pathways"], 2)
            self.assertEqual(summary["called_cazy_substrates"], 1)
            text = format_qc_summary(summary)
            self.assertIn("3 genes, 2 annotated (66.7%)", text)
            self.assertIn("unanimous=1", text)
            self.assertIn("KEGG modules=1, EMERGE pathways=2, CAZy substrates=1", text)

            with mock.patch.multiple(cli, remove_run_manifest=manifest_module.remove_run_manifest,
                                     write_run_manifest=manifest_module.write_run_manifest), \
                    mock.patch.object(cli, "check_annotation_dependencies"), \
                    mock.patch.object(cli, "run_workflow", return_value=0), \
                    contextlib.redirect_stderr(io.StringIO()) as err:
                cli.main(["annotate", "-p", str(fasta), "-D", str(db), "-d", "kofam", "-o", str(out)])
            self.assertIn("QC summary: 3 genes, 2 annotated (66.7%)", err.getvalue())
            recorded = json.loads((out / "kolach_run.json").read_text())
            self.assertEqual(recorded["qc_summary"], {
                **summary, "called_kegg_modules": None, "called_emerge_pathways": None, "called_cazy_substrates": None,
            })
            self.assertNotIn("Called:", err.getvalue())

            # A failed QC summary warns but still writes kolach_run.json with qc_summary=None.
            with mock.patch.multiple(cli, remove_run_manifest=manifest_module.remove_run_manifest,
                                     write_run_manifest=manifest_module.write_run_manifest), \
                    mock.patch.object(cli, "check_annotation_dependencies"), \
                    mock.patch.object(cli, "run_workflow", return_value=0), \
                    mock.patch("kolach.run.summary.compute_qc_summary",
                               side_effect=ValueError("malformed table")) as qc_mock, \
                    contextlib.redirect_stderr(io.StringIO()) as err:
                cli.main(["annotate", "-p", str(fasta), "-D", str(db), "-d", "kofam", "-o", str(out)])
            qc_mock.assert_called_once()
            self.assertIn("could not compute QC summary", err.getvalue())
            recorded_fallback = json.loads((out / "kolach_run.json").read_text())
            self.assertIsNone(recorded_fallback["qc_summary"])

    def test_gene_prediction_flags_are_rejected_for_protein_inputs(self):
        for extra, named in ((["-O", "single"], "--prodigal-mode"), (["-J", "11"], "--translation-table"),
                             (["-w"], "--closed-ends"), (["-J", "26"], "--translation-table"),
                             (["-O", "single", "-w"], "--prodigal-mode, --closed-ends")):
            with self.subTest(extra=extra), mock.patch.object(cli, "run_workflow") as run, \
                    contextlib.redirect_stderr(io.StringIO()) as err, self.assertRaises(SystemExit) as exit_:
                cli.main(["annotate", "-p", "p.faa", "-D", "db", "-d", "kofam", *extra])
            self.assertEqual(exit_.exception.code, 2)
            self.assertIn(f"{named} {'apply' if ',' in named else 'applies'} only to gene prediction",
                          err.getvalue())
            run.assert_not_called()

    def test_add_genome_plot_requires_genome_fasta(self):
        with mock.patch.object(cli, "run_workflow") as run, \
                contextlib.redirect_stderr(io.StringIO()) as err, \
                self.assertRaises(SystemExit) as exit_:
            cli.main(["annotate", "-p", "p.faa", "-D", "db", "-d", "kofam", "-L"])
        self.assertEqual(exit_.exception.code, 2)
        self.assertIn("--add-genome-plot requires --genome-fasta", err.getvalue())
        self.assertIn("kolach plot-genome -a kolach_output -F <genes.gff> [-c <contigs.fna>]", err.getvalue())
        run.assert_not_called()

        # --metadata is accepted on any annotate run (attaches to kolach_genome_summary.tsv).
        with tempfile.TemporaryDirectory() as tmp:
            meta = Path(tmp) / "meta.tsv"
            meta.write_text("genome\thabitat\np\tsoil\n")
            with mock.patch.object(cli, "check_annotation_dependencies"), \
                    mock.patch("kolach.analysis.integrate.read_fasta_ids", return_value=["g1"]), \
                    mock.patch.object(cli, "run_workflow", return_value=0) as run, \
                    contextlib.redirect_stderr(io.StringIO()):
                cli.main(["annotate", "-p", "p.faa", "-D", "db", "-d", "kofam", "-z", str(meta)])
            self.assertEqual(run.call_args.args[1]["metadata"], str(meta))

        args = parse("annotate", "-g", "bin1.fna", "-D", "db", "-d", "kofam", "-L", "-i", "custom_bin", "-z", "meta.tsv")
        config = cli.annotate_config(args)
        self.assertTrue(config["add_genome_plot"])
        self.assertEqual(config["genome_id"], "custom_bin")
        self.assertEqual(config["metadata"], "meta.tsv")

    def test_prodigal_prediction_options_and_help_text(self):
        # Default annotate config keeps meta mode, closed_ends=False, and omits translation_table.
        default_cfg = cli.annotate_config(parse("annotate", "-g", "bin1.fna", "-D", "db", "-d", "kofam"))
        self.assertEqual(default_cfg["prodigal_mode"], "meta")
        self.assertIs(default_cfg["closed_ends"], False)
        self.assertNotIn("translation_table", default_cfg)

        # Explicit options via both long and short flags.
        args = parse("annotate", "-g", "bin1.fna", "-D", "db", "-d", "kofam", "-O", "single", "-J", "25", "-w")
        cfg = cli.annotate_config(args)
        self.assertEqual(cfg["prodigal_mode"], "single")
        self.assertEqual(cfg["translation_table"], 25)
        self.assertIs(cfg["closed_ends"], True)

        auto_cfg = cli.annotate_config(parse("annotate", "-g", "bin1.fna", "-D", "db", "-d", "kofam", "-J", "auto"))
        self.assertEqual(auto_cfg["translation_table"], "auto")

        # Invalid translation table values and incompatible mode/table combos are rejected.
        for bad in (["-J", "999"], ["-J", "invalid"], ["-O", "meta", "-J", "25"], ["-O", "single", "-J", "auto"]):
            with mock.patch.object(cli, "run_workflow") as run, \
                    contextlib.redirect_stderr(io.StringIO()), \
                    self.assertRaises(SystemExit) as exit_:
                cli.main(["annotate", "-g", "bin1.fna", "-D", "db", "-d", "kofam", *bad])
            self.assertEqual(exit_.exception.code, 2)
            run.assert_not_called()

        # Help text mentions pyrodigal, not stale pprodigal.
        help_text = cli.build_parser().format_help()
        self.assertIn("pyrodigal", help_text)
        self.assertNotIn("pprodigal", help_text)

    def test_genome_sheet_cli_options_and_config(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            (root / "a.fna").write_text(">c1\nATG\n")
            (root / "b.fna").write_text(">c1\nATG\n")
            (root / "p.faa").write_text(">g1\nMK\n")

            single_sheet = root / "single.tsv"
            single_sheet.write_text("genome\tgenome_fasta\nmag_custom\ta.fna\n")
            multi_sheet = root / "multi.tsv"
            multi_sheet.write_text("genome\tgenome_fasta\nmag_a\ta.fna\nmag_b\tb.fna\n")
            prot_sheet = root / "prot.tsv"
            prot_sheet.write_text("genome\tprotein_fasta\nmag_p\tp.faa\n")

            # Mutually exclusive with -p and -g.
            for extra in (["-p", "p.faa"], ["-g", "a.fna"]):
                with contextlib.redirect_stderr(io.StringIO()), self.assertRaises(SystemExit):
                    parse("annotate", "-Z", str(single_sheet), *extra, "-D", "db")

            single_cfg = cli.annotate_config(parse("annotate", "-Z", str(single_sheet), "-D", "db", "-d", "kofam"))
            self.assertEqual(single_cfg["genome_fasta"], str((root / "a.fna").resolve()))
            self.assertEqual(single_cfg["genome_id"], "mag_custom")
            self.assertNotIn("genomes", single_cfg)

            multi_cfg = cli.annotate_config(parse("annotate", "--genome-sheet", str(multi_sheet), "-D", "db", "-d", "kofam"))
            self.assertEqual(multi_cfg["input_type"], "genome")
            self.assertEqual([g["name"] for g in multi_cfg["genomes"]], ["mag_a", "mag_b"])

            # --add-genome-plot is rejected for protein genome sheets.
            with mock.patch.object(cli, "run_workflow") as run, \
                    contextlib.redirect_stderr(io.StringIO()) as err, \
                    self.assertRaises(SystemExit) as exit_:
                cli.main(["annotate", "-Z", str(prot_sheet), "-D", "db", "-d", "kofam", "-L"])
            self.assertEqual(exit_.exception.code, 2)
            self.assertIn("--add-genome-plot requires", err.getvalue())
            self.assertIn("kolach plot-genome -a", err.getvalue())
            run.assert_not_called()

    def test_manifest_records_pyrodigal_for_genome_runs(self):
        from kolach.run import manifest as manifest_module

        tools = manifest_module.tool_versions({"databases": ["kofam"]}, predicted_genes=True)
        self.assertIn("pyrodigal", tools["packages"])
        self.assertNotIn("pprodigal", tools["packages"])
        self.assertNotIn("prodigal", tools["executables"])

    def test_specialise_rerun_single_and_multi_genome_without_tool_outputs(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            # Single-genome run with no tools/ directory (--keep-tool-outputs off).
            single = root / "single_run"
            (single / "annotations").mkdir(parents=True)
            (single / "metabolism").mkdir(parents=True)
            (single / "annotations" / "kolach_annotations.tsv").write_text("gene_id\taccepted_ko\ng1\tK00001\n")
            (single / "metabolism" / "kolach_graftm_markers.tsv").write_text(
                "gene_id\tstatus\trefined_feature\tgate_ko\tgate_source\n"
            )
            (single / "metabolism" / "kolach_specialisation_metadata.json").write_text(
                json.dumps({"genome_id": "mag1", "graftm_bundle": "v1", "kegg_modules": {"include_signature": False}})
            )
            with mock.patch("kolach.metabolism.specialise.specialise",
                            return_value={"specialisations": root / "out1" / "kolach_specialisations.tsv"}) as spec, \
                    contextlib.redirect_stdout(io.StringIO()):
                cli.main(["specialise", "-a", str(single), "-o", str(root / "out1"), "-m", "meta.tsv"])
            self.assertEqual(spec.call_args.kwargs["genome_id"], "mag1")
            self.assertIsNone(spec.call_args.kwargs["genome_column"])
            self.assertEqual(spec.call_args.kwargs["markers"], single / "metabolism" / "kolach_graftm_markers.tsv")
            self.assertEqual(spec.call_args.kwargs["metadata_path"], "meta.tsv")

            # Multi-genome run with no tools/ directory (--keep-tool-outputs off).
            multi = root / "multi_run"
            (multi / "annotations").mkdir(parents=True)
            (multi / "metabolism").mkdir(parents=True)
            (multi / "annotations" / "kolach_annotations.tsv").write_text(
                "gene_id\tgenome\tsource_gene_id\taccepted_ko\nmag1__g1\tmag1\tg1\tK00001\n"
            )
            (multi / "metabolism" / "kolach_graftm_markers.tsv").write_text(
                "gene_id\tgenome\tsource_gene_id\tstatus\trefined_feature\tgate_ko\tgate_source\n"
            )
            (multi / "metabolism" / "kolach_specialisation_metadata.json").write_text(
                json.dumps({"genome_id": None, "genome_column": "genome", "graftm_bundle": "v1"})
            )
            with mock.patch("kolach.metabolism.specialise.specialise",
                            return_value={"specialisations": root / "out2" / "kolach_specialisations.tsv"}) as spec, \
                    contextlib.redirect_stdout(io.StringIO()):
                cli.main(["specialise", "-a", str(multi), "-o", str(root / "out2")])
            self.assertIsNone(spec.call_args.kwargs["genome_id"])
            self.assertEqual(spec.call_args.kwargs["genome_column"], "genome")
            self.assertEqual(spec.call_args.kwargs["markers"], multi / "metabolism" / "kolach_graftm_markers.tsv")

    def test_report_plot_genome_and_export_cli_wiring(self):
        from kolach.analysis.export import EXPORT_FORMATS

        self.assertEqual(cli.EXPORT_FORMATS, EXPORT_FORMATS)

    def test_download_eggnog_mmseqs_cli_and_slurm_defaults(self):
        default_cfg = cli.download_config(parse("download", "-D", "db", "-d", "eggnog"))
        self.assertIs(default_cfg["eggnog_mmseqs"], False)

        mmseqs_cfg = cli.download_config(parse("download", "-D", "db", "-d", "eggnog", "-M"))
        self.assertIs(mmseqs_cfg["eggnog_mmseqs"], True)

        mmseqs_long = cli.download_config(parse("download", "-D", "db", "-d", "eggnog", "--eggnog-mmseqs"))
        self.assertIs(mmseqs_long["eggnog_mmseqs"], True)

        # --eggnog-mmseqs without 'eggnog' in --databases is rejected cleanly.
        for bad in (["download", "-D", "db", "-d", "kofam", "-M"], ["download", "-D", "db", "-K", "-M"]):
            with mock.patch.object(cli, "run_workflow") as run, \
                    contextlib.redirect_stderr(io.StringIO()) as err, \
                    self.assertRaises(SystemExit) as exit_:
                cli.main(bad)
            self.assertEqual(exit_.exception.code, 2)
            self.assertIn("--eggnog-mmseqs requires 'eggnog'", err.getvalue())
            run.assert_not_called()

        profile = cli.load_profile(cli.SLURM_PROFILE)
        self.assertEqual(profile["set-threads"]["predict_genes"], 8)
        self.assertEqual(profile["set-resources"]["predict_genes"], {"mem_mb": 32000, "runtime": 120})
        self.assertEqual(profile["set-threads"]["download_eggnog_mmseqs"], 1)
        self.assertIn("download_eggnog_mmseqs", profile["set-resources"])

        with mock.patch("kolach.report.viewer.build_report", return_value=Path("r.html")) as build_rep, \
                contextlib.redirect_stdout(io.StringIO()):
            cli.main(["report", "-a", "run_dir", "-D", "db", "-C", "cmp_dir", "-M", "meta.tsv"])
        self.assertEqual(build_rep.call_args.kwargs["compare_dir"], "cmp_dir")
        self.assertEqual(build_rep.call_args.kwargs["metadata"], "meta.tsv")

        with mock.patch("kolach.report.viewer.build_genome_plot", return_value=Path("p.html")) as build_plot, \
                contextlib.redirect_stdout(io.StringIO()):
            cli.main(["plot-genome", "-a", "run_dir", "-M", "meta.tsv"])
        self.assertEqual(build_plot.call_args.kwargs["metadata"], "meta.tsv")

        with contextlib.redirect_stderr(io.StringIO()), self.assertRaises(SystemExit) as exit_:
            cli.main(["export", "-o", "out"])
        self.assertEqual(exit_.exception.code, 2)

        with mock.patch("kolach.analysis.export.export_annotations",
                        return_value={"kegg-mapper": [Path("out/kegg.tsv")]}) as exp, \
                contextlib.redirect_stdout(io.StringIO()):
            cli.main(["export", "-a", "run_dir", "-o", "out", "-f", "kegg-mapper", "anvio",
                      "-A", "-g", "mag1", "--anvio-gene-map", "anvio-ids.tsv"])
        self.assertEqual(exp.call_args.args, ("out",))
        self.assertEqual(exp.call_args.kwargs["annotation_dir"], "run_dir")
        self.assertEqual(exp.call_args.kwargs["formats"], ["kegg-mapper", "anvio"])
        self.assertTrue(exp.call_args.kwargs["include_alternatives"])
        self.assertEqual(exp.call_args.kwargs["genomes"], ["mag1"])
        self.assertEqual(exp.call_args.kwargs["anvio_gene_map"], "anvio-ids.tsv")

    def test_download_retries_incomplete_eggnog_install(self):
        with tempfile.TemporaryDirectory() as tmp:
            eggnog = Path(tmp) / "eggnog"
            eggnog.mkdir()
            (eggnog / ".download_complete").touch()
            with mock.patch.object(cli, "run_workflow", return_value=0) as run:
                cli.main(["download", "-D", tmp, "-d", "eggnog", "-n"])
            self.assertIn("download_eggnog", run.call_args.kwargs["extra_args"])

    def test_download_forces_mmseqs_refresh_only_for_an_invalid_completed_install(self):
        with tempfile.TemporaryDirectory() as tmp:
            eggnog = Path(tmp) / "eggnog"
            mmseqs = eggnog / "mmseqs"
            mmseqs.mkdir(parents=True)
            marker = eggnog / ".mmseqs_download_complete"
            marker.touch()
            args = ["download", "-D", tmp, "-d", "eggnog", "-M", "-n"]
            with mock.patch.object(cli, "run_workflow", return_value=0) as run:
                cli.main(args)
            self.assertEqual(run.call_args.kwargs["extra_args"],
                             ["--rerun-triggers", "mtime", "--forcerun", "download_eggnog_mmseqs", "-n"])
            for suffix in ("", ".index", ".dbtype", "_h", "_h.index", "_h.dbtype"):
                (mmseqs / f"mmseqs.db{suffix}").write_bytes(b"db")
            with mock.patch.object(cli, "run_workflow", return_value=0) as run:
                cli.main(args)
            self.assertEqual(run.call_args.kwargs["extra_args"], ["--rerun-triggers", "mtime", "-n"])
            self.assertTrue(marker.is_file())


class TestKolachDbEnvAndCliArch(unittest.TestCase):
    def test_workflow_helpers_are_reexported_from_run_workflow(self):
        from kolach.run import workflow

        for name in (
            "SLURM_PROFILE",
            "DEFAULT_SLURM_JOBS",
            "load_profile",
            "profile_default_resources",
            "check_slurm_extra",
            "slurm_arguments",
            "run_workflow",
            "run_controller",
            "check_kegg_module_cache",
            "check_kegg_maps_cache",
            "check_annotation_dependencies",
        ):
            self.assertIs(getattr(cli, name), getattr(workflow, name), name)

    def test_kolach_db_fallback_across_subcommands(self):
        with mock.patch.dict(os.environ, {"KOLACH_DB": "/env/kolach-db"}, clear=False):
            # download
            with mock.patch.object(cli, "run_workflow", return_value=0) as run:
                cli.main(["download", "-d", "kofam"])
            self.assertEqual(run.call_args.args[1]["database_dir"], "/env/kolach-db")

            # explicit -D overrides KOLACH_DB
            with mock.patch.object(cli, "run_workflow", return_value=0) as run:
                cli.main(["download", "-D", "/explicit/db", "-d", "kofam"])
            self.assertEqual(run.call_args.args[1]["database_dir"], "/explicit/db")

            # annotate
            with mock.patch.object(cli, "check_annotation_dependencies"), \
                    mock.patch("kolach.analysis.integrate.read_fasta_ids", return_value=["g1"]), \
                    mock.patch.object(cli, "run_workflow", return_value=0) as run, \
                    contextlib.redirect_stderr(io.StringIO()):
                cli.main(["annotate", "-p", "p.faa", "-d", "kofam"])
            self.assertEqual(run.call_args.args[1]["database_dir"], "/env/kolach-db")

            # integrate (with --add-pathways)
            with mock.patch("kolach.analysis.integrate.integrate_annotations") as integ, \
                    mock.patch("kolach.kegg.pathways.annotate_pathways") as pathw:
                cli.main(["integrate", "-o", "out.tsv", "-P"])
            self.assertEqual(integ.call_args.kwargs["database_dir"], "/env/kolach-db")
            self.assertEqual(pathw.call_args.kwargs["database_dir"], "/env/kolach-db")

            # pathway
            with mock.patch("kolach.kegg.pathways.annotate_pathways") as pathw:
                cli.main(["pathway", "-a", "ann.tsv", "-o", "out.tsv"])
            self.assertEqual(pathw.call_args.kwargs["database_dir"], "/env/kolach-db")

            # report
            with mock.patch("kolach.report.viewer.build_report", return_value=Path("r.html")) as build_rep, \
                    contextlib.redirect_stdout(io.StringIO()):
                cli.main(["report", "-a", "run_dir"])
            self.assertEqual(build_rep.call_args.args[1], "/env/kolach-db")

            # plot-genome
            with mock.patch("kolach.report.viewer.build_genome_plot", return_value=Path("p.html")) as build_plot, \
                    contextlib.redirect_stdout(io.StringIO()):
                cli.main(["plot-genome", "-a", "run_dir"])
            self.assertEqual(build_plot.call_args.args[1], "/env/kolach-db")

            # compare (--features pathway)
            with mock.patch("kolach.analysis.compare.resolve_compare_inputs",
                            return_value=("ann.tsv", None, None, None)), \
                    mock.patch("kolach.analysis.compare.compare_groups") as cmp_mock:
                cli.main(["compare", "-d", "run_dir", "-g", "groups.tsv", "-f", "pathway", "-o", "cmp_out"])
            self.assertEqual(cmp_mock.call_args.kwargs["database_dir"], "/env/kolach-db")

            # check
            with mock.patch("kolach.run.check.run_checks", return_value={"exit_code": 0}) as check_mock, \
                    mock.patch("kolach.run.check.format_check_report", return_value="ok"), \
                    contextlib.redirect_stdout(io.StringIO()):
                cli.main(["check"])
            self.assertEqual(check_mock.call_args.kwargs["database_dir"], "/env/kolach-db")

            # specialise
            with tempfile.TemporaryDirectory() as tmp:
                root = Path(tmp)
                run_dir = root / "run"
                (run_dir / "annotations").mkdir(parents=True)
                (run_dir / "metabolism").mkdir(parents=True)
                (run_dir / "annotations" / "kolach_annotations.tsv").write_text("gene_id\taccepted_ko\ng1\tK00001\n")
                (run_dir / "metabolism" / "kolach_graftm_markers.tsv").write_text(
                    "gene_id\tstatus\trefined_feature\tgate_ko\tgate_source\n"
                )
                with mock.patch("kolach.metabolism.specialise.specialise",
                                return_value={"specialisations": root / "out" / "s.tsv"}) as spec, \
                        contextlib.redirect_stdout(io.StringIO()):
                    cli.main(["specialise", "-a", str(run_dir), "-o", str(root / "out"), "-i", "mag1"])
                self.assertEqual(spec.call_args.kwargs["database_dir"], "/env/kolach-db")

    def test_missing_database_dir_and_kolach_db_reports_both(self):
        clean_env = {k: v for k, v in os.environ.items() if k != "KOLACH_DB"}
        cases = [
            ["download", "-d", "kofam"],
            ["annotate", "-p", "p.faa", "-d", "kofam"],
            ["pathway", "-a", "ann.tsv", "-o", "out.tsv"],
            ["report", "-a", "run_dir"],
            ["integrate", "-o", "out.tsv", "-P"],
            ["compare", "-a", "ann.tsv", "-g", "groups.tsv", "-f", "pathway", "-o", "cmp_out"],
        ]
        with mock.patch.dict(os.environ, clean_env, clear=True):
            for argv in cases:
                with self.subTest(argv=argv), \
                        contextlib.redirect_stderr(io.StringIO()) as err, \
                        self.assertRaises(SystemExit) as exit_:
                    cli.main(argv)
                self.assertEqual(exit_.exception.code, 2)
                self.assertIn("--database-dir", err.getvalue())
                self.assertIn("KOLACH_DB", err.getvalue())

    def test_pathway_progress_respects_quiet_and_uses_stderr(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            (root / "ko00001.json").write_text('{"name": "root", "children": []}')
            table = root / "input.tsv"
            table.write_text("gene_id\taccepted_ko\ng1\tK00001\n")
            args = ["pathway", "-a", str(table), "-D", tmp, "-o", str(root / "out.tsv")]
            for flags in (["--quiet"], []):
                with self.subTest(flags=flags), contextlib.redirect_stdout(io.StringIO()) as out, \
                        contextlib.redirect_stderr(io.StringIO()) as err:
                    cli.main(flags + args)
                    self.assertEqual(out.getvalue(), "")
                    if flags:
                        self.assertNotIn("[kolach]", err.getvalue())
                    else:
                        self.assertIn("[kolach] Wrote", err.getvalue())

    def test_root_quiet_and_debug_flags_and_logging_behavior(self):
        # Root -q and -d do not conflict with annotate's -q (--slurm-partition) or -d (--databases).
        args = parse("-q", "annotate", "-p", "p.faa", "-D", "db", "-d", "kofam", "-x", "slurm", "-A", "A", "-q", "cpu")
        self.assertTrue(args.quiet)
        self.assertFalse(args.debug)
        self.assertEqual(args.databases, ["kofam"])
        self.assertEqual(args.slurm_partition, "cpu")

        # -q and -d are mutually exclusive on the root parser.
        with contextlib.redirect_stderr(io.StringIO()), self.assertRaises(SystemExit):
            parse("-q", "-d", "check")

        # -q suppresses INFO log messages on stderr; -d emits DEBUG messages.
        with tempfile.TemporaryDirectory() as tmp:
            TestDatabaseDetection.make_db(tmp, ["kofam"])
            with mock.patch.object(cli, "check_annotation_dependencies"), \
                    mock.patch("kolach.analysis.integrate.read_fasta_ids", return_value=["g1"]), \
                    mock.patch.object(cli, "run_workflow", return_value=0) as run, \
                    contextlib.redirect_stderr(io.StringIO()) as err_quiet:
                cli.main(["-q", "annotate", "-p", "p.faa", "-D", tmp])
            self.assertNotIn("using downloaded databases", err_quiet.getvalue())
            self.assertTrue(run.call_args.kwargs["quiet"])

            with mock.patch.dict(os.environ, {"KOLACH_DB": tmp}, clear=False), \
                    mock.patch.object(cli, "run_workflow", return_value=0) as run, \
                    contextlib.redirect_stderr(io.StringIO()) as err_debug:
                cli.main(["-d", "download", "-d", "kofam", "-n"])
            self.assertIn("DEBUG", err_debug.getvalue())
            self.assertIn("KOLACH_DB", err_debug.getvalue())
            self.assertTrue(run.call_args.kwargs["debug"])

    def test_grouped_help_and_examples_and_kolach_db_docs(self):
        parser = cli.build_parser()
        main_help = parser.format_help()
        self.assertIn("Examples:", main_help)
        self.assertIn("KOLACH_DB", main_help)

        subparsers = parser._subparsers._group_actions[0].choices
        for name in ("download", "annotate", "integrate", "compare", "report", "export", "check"):
            help_text = subparsers[name].format_help()
            self.assertIn("Examples:", help_text, name)
        for name in ("download", "annotate", "integrate", "pathway", "specialise", "report",
                     "plot-genome", "compare", "check"):
            help_text = subparsers[name].format_help()
            self.assertIn("KOLACH_DB", help_text, name)

        annotate_help = subparsers["annotate"].format_help()
        for heading in ("Inputs:", "Gene prediction (pyrodigal):", "Databases:", "Tool options:",
                        "Consensus & pathways:", "Outputs & downstream analyses:", "Slurm execution:"):
            self.assertIn(heading, annotate_help)


if __name__ == "__main__":
    unittest.main()
