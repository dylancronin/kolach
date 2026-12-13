"""KEGG conversion, independent coverage expectations, and offline cache behavior."""

import csv
import hashlib
import io
from itertools import combinations, product
import json
from pathlib import Path
import tempfile
import unittest
from unittest.mock import patch

from kolach.metabolism.evaluate import evaluate_pathway, parse_expression
from kolach.metabolism.modules import (
    MODULES_CACHE, download_kegg_modules, evaluate_kegg_modules, is_valid_modules_json,
    load_kegg_modules, parse_kegg_module,
)
from kolach.metabolism.specialise import specialise
from kolach.run.layout import output_path


PATHWAY = "Pathway modules; Test"
SIGNATURE = "Signature modules; Module set"
GLYCOLYSIS = (
    "(K00844,K12407,K00845,K25026,K00886,K08074,K00918) (K01810,K06859,K13810,K15916) "
    "(K00850,K16370,K21071,K24182,K00918) (K01623,K01624,K11645,K16305,K16306) K01803 "
    "(((K00134,K00150) K00927),K11389) (K01834,K15633,K15634,K15635) (K01689,K27394) (K00873,K12406)"
)
TCA = (
    "(K01647,K05942,K01659) (K01681,K27802,K01682) (K00031,K00030) "
    "(((K00164+K00658,K01616)+K00382),(K00174+K00175-K00177-K00176)) "
    "(K01902+K01903,K01899+K01900,K18118) "
    "((K00234+K00235+K00236+(K00237,K25801)),(K00239+K00240+K00241-(K00242,K18859,K18860)),"
    "(K00244+K00245+K00246-K00247)) (K01676,K01679,K01677+K01678) (K00026,K00025,K00024,K00116)"
)
TCA_KOS = (
    "K01647 K01681 K00031 K00174 K00175 K01902 K01903 K00239 K00240 K00241 K01676 K00026"
)
TCA_PROOF_KOS = (set(TCA_KOS.split()) - {"K00241", "K00026"}) | {"K00177", "K00242"}
SUCCINYL_DAP = (
    "(K00928,K12524,K12525,K12526) K00133 K01714 K00215 K00674 (K00821,K14267) K01439 K01778 (K01586,K12526)"
)
COMPLEX_I = (
    "K00330+(K00331+K00332+K00333,K00331+K13378,K13380)+K00334+K00335+K00336+K00337+"
    "K00338+K00339+K00340+(K00341+K00342)+K00343"
)
LYSW = "K05826\nK05827 K05828 K05829 K05830 K05831"


def module_record(definition, name="Test module", module_class=PATHWAY):
    return {"name": name, "class": module_class, "definition": definition}


def write_fixture_cache(directory, records):
    path = directory / MODULES_CACHE
    path.write_text(json.dumps({"modules": records}), encoding="utf-8")
    return path


def flat_entry(module_id, definition="K00001", module_class=PATHWAY):
    body = f"ENTRY       {module_id}            Module\nNAME        Test module\n"
    body += f"CLASS       {module_class}\nDEFINITION  " + definition.replace("\n", "\n            ")
    return body + "\nORTHOLOGY   K32100 unrelated\n///\n"


def scores(row):
    return tuple(row[column] for column in
                 ("reaction_coverage", "ko_coverage", "strict_step_completeness", "steps_needed", "called"))


class TestKeggConversion(unittest.TestCase):
    def test_real_kegg_definitions(self):
        rule = parse_kegg_module("M00001", GLYCOLYSIS)
        self.assertEqual(rule.routes, (tuple(str(index) for index in range(1, 10)),))
        self.assertEqual(rule.reactions["6"], parse_expression("((K00134,K00150)+K00927),K11389"))

        rule = parse_kegg_module("M00009", TCA)
        self.assertEqual(len(rule.reactions), 8)
        self.assertEqual(rule.reactions["4"],
                         parse_expression("((K00164+K00658,K01616)+K00382),(K00174+K00175)"))
        self.assertEqual(rule.reactions["6"], parse_expression(
            "(K00234+K00235+K00236+(K00237,K25801)),(K00239+K00240+K00241),(K00244+K00245+K00246)"))

        repeated = parse_kegg_module("M00031", LYSW)
        self.assertEqual(repeated.routes, (("1", "2", "3", "4", "5", "6"),))
        self.assertEqual(list(repeated.reactions.values()),
                         [parse_expression(f"K{ko:05}") for ko in range(5826, 5832)])
        self.assertEqual(parse_kegg_module("M00144", COMPLEX_I).reactions, {"1": parse_expression(COMPLEX_I)})

    def test_placeholders_optional_steps_and_repeat_steps(self):
        rule = parse_kegg_module("M00001",
                                 "K00001 -K00002 -(K00003+K00004) -- ( K00005 -K00006 ) K00001")
        self.assertEqual(rule.routes, (("1", "2", "3"),))
        self.assertEqual(list(rule.reactions.values()),
                         [parse_expression(ko) for ko in ("K00001", "K00005", "K00001")])

    def test_leading_optional_component_keeps_required_sibling(self):
        rule = parse_kegg_module("M00001", "-K00001+K00002 -K00003,K00004")
        self.assertEqual(rule.routes, (("1", "2"),))
        self.assertEqual(list(rule.reactions.values()),
                         [parse_expression("K00002"), parse_expression("K00004")])

    def test_errors_name_module(self):
        for definition in ("", "-K00001 --", "(K00001,K00002", "K00001)", "T00001", "K000010",
                           "K00001+", "K00001-(K00002,)", "K00001,K00002/", "()", "K00001++K00002"):
            with self.subTest(definition=definition), self.assertRaisesRegex(ValueError, "KEGG module M12345"):
                parse_kegg_module("M12345", definition)


class TestKeggCoverage(unittest.TestCase):
    def setUp(self):
        self.directory = tempfile.TemporaryDirectory()
        self.addCleanup(self.directory.cleanup)
        self.root = Path(self.directory.name)

    def load(self, records):
        return load_kegg_modules(write_fixture_cache(self.root, records))[0]

    def test_real_modules_have_independent_expected_scores(self):
        cases = {
            "M00001": (GLYCOLYSIS, "K00844 K01810 K00850 K01623 K01803 K00134 K00927 K01834 K01689 K00873",
                       "K00927", (1, 9 / 10, 8 / 9, 9, True)),
            "M00009": (TCA, TCA_KOS, "K00241", (1, 11 / 12, 7 / 8, 8, True)),
            "M00016": (SUCCINYL_DAP, "K00928 K00133 K01714 K00215 K00674 K00821 K01439 K01778 K01586",
                       "K01439", (8 / 9, 8 / 9, 8 / 9, 9, True)),
            "M00031": (LYSW, "K05826 K05827 K05828 K05829 K05830 K05831",
                       "K05826", (5 / 6, 5 / 6, 5 / 6, 6, True)),
            "M00144": (COMPLEX_I, "K00330 K13380 K00334 K00335 K00336 K00337 K00338 K00339 K00340 "
                       "K00341 K00342 K00343", "K00343", (1, 11 / 12, 0, 1, True)),
        }
        for module_id, (definition, full, missing, partial_scores) in cases.items():
            with self.subTest(module=module_id):
                modules = self.load({module_id: module_record(definition)})
                features = set(full.split())
                rows = evaluate_kegg_modules(modules, {"Empty": set(), "Full": features,
                                                       "Partial": features - {missing}})
                steps = partial_scores[3]
                self.assertEqual([scores(row) for row in rows], [(0, 0, 0, steps, False),
                                                                 (1, 1, 1, steps, True), partial_scores])
                self.assertIn(missing, rows[-1]["missing_features"].split(";"))

    def test_tca_worked_example_reports_hand_calculated_coverage(self):
        write_fixture_cache(self.root, {"M00009": module_record(
            TCA, "Citrate cycle (TCA cycle, Krebs cycle)",
            "Pathway modules; Carbohydrate metabolism; Central carbohydrate metabolism",
        )})
        annotations = self.root / "annotations.tsv"
        annotations.write_text("gene_id\taccepted_ko\n" +
                               "".join(f"gene_{index}\t{ko}\n" for index, ko in enumerate(sorted(TCA_PROOF_KOS))))
        paths = specialise(annotations, self.root / "out", genome_id="demo", database_dir=self.root,
                           write_matrices=True)
        with paths["kegg_modules"].open(newline="") as handle:
            row, = csv.DictReader(handle, delimiter="\t")
        self.assertEqual(row["module_id"], "M00009")
        self.assertEqual(row["called"], "True")
        self.assertEqual(int(row["steps_needed"]), 8)
        self.assertEqual(float(row["reaction_coverage"]), 7 / 8)
        self.assertEqual(float(row["ko_coverage"]), 10 / 12)
        self.assertEqual(float(row["strict_step_completeness"]), 6 / 8)
        self.assertEqual(set(row["supporting_features"].split(";")), TCA_PROOF_KOS - {"K00177", "K00242"})
        self.assertEqual(row["missing_features"], "K00024;K00025;K00026;K00116;K00241")
        self.assertEqual(paths["kegg_module_matrix"].read_text(), "genome\tM00009\ndemo\tTrue\n")

    def test_coverage_and_threshold_edges_against_legacy(self):
        modules = self.load({"M00001": module_record("K00001 (K00002+K00003,K00004) K00005 K00006")})
        features = {"K00001", "K00002", "K00005"}
        # KO coverage 3/5: the absent last step stays in the denominator.
        for reaction, ko, called in [(0.7, 0.6, True), (0.75, 0.6, True),
                                     (0.76, 0.6, False), (0.75, 0.61, False)]:
            row, = evaluate_kegg_modules(modules, {"g": features}, reaction_threshold=reaction, ko_threshold=ko)
            self.assertEqual(scores(row), (0.75, 0.6, 0.5, 4, called))
            legacy = evaluate_pathway(modules["M00001"].rule, features, reaction, ko)
            for column in ("reaction_coverage", "ko_coverage", "called", "supporting_features", "missing_features"):
                self.assertEqual(row[column], legacy[column])

    def test_all_ko_subsets_against_an_independent_enumeration(self):
        modules = self.load({"M00001": module_record("(K00001+K00002,K00003) K00004 K00001 -K00005 --")})
        # Explicit biological alternatives. This fixture is independent of the converter and evaluator.
        steps = [({"K00001", "K00002"}, {"K00003"}), ({"K00004"},), ({"K00001"},)]
        universe = tuple(f"K{index:05}" for index in range(1, 6))
        for count in range(len(universe) + 1):
            for present in combinations(universe, count):
                present = set(present)
                with self.subTest(present=present):
                    # Steps with evidence use their evidenced alternatives; absent steps
                    # stay in the KO denominator through any alternative.
                    choices = [[option for option in step if option & present] for step in steps]
                    reaction = sum(bool(choice) for choice in choices) / 3
                    strict = sum(any(option <= present for option in step) for step in steps) / 3
                    ko = max((sum(len(option & present) for option in route) /
                              (sum(map(len, route)) or 1))
                             for route in product(*(choice or list(step) for choice, step in zip(choices, steps))))
                    row, = evaluate_kegg_modules(modules, {"g": present})
                    self.assertEqual(scores(row), (reaction, ko, strict, 3, reaction >= 0.7 and ko >= 0.6))

    def test_signature_dependencies_follow_called_modules_per_genome(self):
        modules = self.load({
            "M00001": module_record("M00002,K00003", module_class=SIGNATURE),
            "M00002": module_record("M00005", module_class=SIGNATURE),
            "M00003": module_record("M00004", module_class=SIGNATURE),
            "M00004": module_record("M00003", module_class=SIGNATURE),
            "M00005": module_record("K00001+K00002+K00003"),
            "M00006": module_record("M99999", module_class=SIGNATURE),
        })
        features = {"a": {"K00001", "K00002"}, "b": {"K00001"}}
        self.assertEqual([row["module_id"] for row in evaluate_kegg_modules(modules, features)], ["M00005"] * 2)
        with self.assertWarnsRegex(UserWarning, "M00003, M00004, M00006"):
            rows = evaluate_kegg_modules(modules, features, include_signature=True)
        self.assertEqual([(row["genome"], row["module_id"], row["called"]) for row in rows],
                         [(genome, module_id, genome == "a")
                          for genome in features for module_id in ("M00001", "M00002", "M00005")])
        self.assertEqual(rows[2]["strict_step_completeness"], 0)
        self.assertEqual(rows[1]["strict_step_completeness"], 1)
        self.assertEqual(rows[0]["supporting_features"], "M00002")
        self.assertEqual(features["a"], {"K00001", "K00002"})

    def test_specialise_reports_and_cache_provenance(self):
        cache = write_fixture_cache(self.root, {
            "M00001": module_record("K10944"),
            "M00002": module_record("K00002"),
        })
        annotations = self.root / "kolach_annotations.tsv"
        annotations.write_text("gene_id\tgenome\taccepted_ko\talternative_kos\n"
                               "g1\t001\tK10944\tK00002\ng2\t002\t-\tK00002\n")
        markers = self.root / "markers.tsv"
        markers.write_text("gene_id\tfeature\n" "g1\tpmoA\n")
        out = self.root / "out"
        paths = specialise(annotations, out, database_dir=self.root, markers=markers, write_matrices=True)
        with paths["kegg_modules"].open(newline="") as handle:
            rows = list(csv.DictReader(handle, delimiter="\t"))
        self.assertEqual([(row["genome"], row["module_id"], row["called"]) for row in rows],
                         [("001", "M00001", "True"), ("001", "M00002", "False"),
                          ("002", "M00001", "False"), ("002", "M00002", "False")])
        self.assertEqual(paths["kegg_module_matrix"].read_text(),
                         "genome\tM00001\tM00002\n001\tTrue\tFalse\n002\tFalse\tFalse\n")
        metadata = json.loads(paths["metadata"].read_text())
        self.assertEqual(metadata["kegg_modules"], {"path": str(cache), "sha256": hashlib.sha256(cache.read_bytes()).hexdigest(),
                                                    "include_signature": False, "write_matrices": True})
        # The source metadata locates the cache for a standalone rerun.
        source_meta = output_path(self.root, paths["metadata"].name)
        source_meta.parent.mkdir(parents=True, exist_ok=True)
        source_meta.write_text(json.dumps(metadata))
        rerun = specialise(annotations, out, markers=markers)
        self.assertEqual(rerun["kegg_modules"], paths["kegg_modules"])
        self.assertFalse(paths["kegg_module_matrix"].exists())
        write_fixture_cache(self.root, {"M00001": module_record("K10944")})
        with self.assertWarnsRegex(UserWarning, "changed since the annotation run"):
            specialise(annotations, out, markers=markers)
        cache.unlink()
        # A recorded cache that has gone stops the run instead of dropping the report.
        with self.assertRaisesRegex(FileNotFoundError, "recorded by the annotation run"):
            specialise(annotations, out, markers=markers)
        self.assertTrue(paths["kegg_modules"].exists())
        source_meta.unlink()
        self.assertNotIn("kegg_modules", specialise(annotations, out, markers=markers))
        self.assertFalse(paths["kegg_modules"].exists())
        with self.assertRaisesRegex(ValueError, "requires a cache"):
            specialise(annotations, out, write_matrices=True)
        with self.assertRaisesRegex(FileNotFoundError, "KEGG module cache"):
            specialise(annotations, out, database_dir=self.root)


class TestSpecialiseCommand(unittest.TestCase):
    def test_standalone_specialise_reuses_recorded_module_options(self):
        from kolach import cli
        with tempfile.TemporaryDirectory() as directory:
            source = Path(directory) / "run"
            source.mkdir()
            for name in ("kolach_annotations.tsv", "kolach_graftm_markers.tsv"):
                target = output_path(source, name)
                target.parent.mkdir(parents=True, exist_ok=True)
                target.write_text("gene_id\n")
            meta = output_path(source, "kolach_specialisation_metadata.json")
            meta.parent.mkdir(parents=True, exist_ok=True)
            cache = Path(directory) / "cache.json"
            cache.write_text("{}")
            meta.write_text(json.dumps({
                "genome_id": "g", "kegg_modules": {"path": str(cache), "include_signature": True,
                                                    "write_matrices": True}}))
            env_db = str(Path(directory) / "env-db")
            with patch.dict("os.environ", {"KOLACH_DB": env_db}), \
                    patch("kolach.metabolism.specialise.specialise",
                       return_value={"specialisations": "out"}) as run:
                args = ["specialise", "-a", str(source), "-o", str(Path(directory) / "out")]
                cli.main(args)
                self.assertIsNone(run.call_args.kwargs["database_dir"])
                self.assertTrue(run.call_args.kwargs["include_signature"])
                self.assertTrue(run.call_args.kwargs["write_matrices"])

                cli.main([*args, "-D", "explicit-db"])
                self.assertEqual(run.call_args.kwargs["database_dir"], "explicit-db")

                # A recorded cache that no longer exists falls back to $KOLACH_DB.
                cache.unlink()
                cli.main(args)
                self.assertEqual(run.call_args.kwargs["database_dir"], env_db)


class TestKeggDownload(unittest.TestCase):
    def setUp(self):
        self.directory = tempfile.TemporaryDirectory()
        self.addCleanup(self.directory.cleanup)
        self.root = Path(self.directory.name)

    def test_batching_rate_limit_continuations_and_cache_reuse(self):
        ids = [f"M{number:05}" for number in range(1, 12)]
        listing = "\n".join(f"{'md:' if i == 0 else ''}{module_id}\tSome name" for i, module_id in enumerate(ids))
        first_batch = "".join(flat_entry(module_id) for module_id in ids[:10])
        last_batch = flat_entry(ids[-1], "M00001\nK00001", SIGNATURE)
        with patch("kolach.metabolism.modules.urlopen",
                   side_effect=[io.BytesIO(payload.encode()) for payload in (listing, first_batch, last_batch)]) as fetch, \
             patch("kolach.metabolism.modules.time.sleep") as sleep:
            path = download_kegg_modules(self.root, verbose=False)
            self.assertEqual(download_kegg_modules(self.root, verbose=False), path)
        requests = [call.args[0] for call in fetch.call_args_list]
        self.assertEqual([request.full_url for request in requests],
                         ["https://rest.kegg.jp/list/module",
                          "https://rest.kegg.jp/get/" + "+".join(ids[:10]),
                          f"https://rest.kegg.jp/get/{ids[-1]}"])
        self.assertTrue(all(request.get_header("User-agent").startswith("kolach/") for request in requests))
        self.assertEqual([call.args for call in sleep.call_args_list], [(0.35,), (0.35,)])
        self.assertTrue(is_valid_modules_json(path))
        modules, _ = load_kegg_modules(path)
        self.assertEqual(list(modules), ids)
        self.assertTrue(modules[ids[-1]].is_signature)
        self.assertEqual(modules[ids[-1]].dependencies, {"M00001"})
        self.assertEqual(json.loads(path.read_text())["modules"][ids[-1]]["definition"], "M00001\nK00001")

    def test_cache_gets_umask_permissions(self):
        import os
        listing, batch = "M00001\tSome name\n", flat_entry("M00001")
        previous = os.umask(0o022)
        try:
            with patch("kolach.metabolism.modules._fetch", side_effect=[listing, batch]), \
                 patch("kolach.metabolism.modules.time.sleep"):
                path = download_kegg_modules(self.root, verbose=False)
        finally:
            os.umask(previous)
        self.assertEqual(path.stat().st_mode & 0o777, 0o644)

    def test_dropped_connections_retry(self):
        import http.client
        from kolach.metabolism.modules import _fetch
        for error in (http.client.IncompleteRead(b""), http.client.RemoteDisconnected("closed"),
                      ConnectionResetError("reset")):
            with self.subTest(error=type(error).__name__), \
                 patch("kolach.metabolism.modules.urlopen",
                       side_effect=[error, io.BytesIO(b"M00001\tGlycolysis\n")]) as fetch, \
                 patch("kolach.metabolism.modules.time.sleep"):
                self.assertEqual(_fetch("list/module"), "M00001\tGlycolysis\n")
                self.assertEqual(fetch.call_count, 2)

    def test_failed_refresh_preserves_a_valid_cache(self):
        path = write_fixture_cache(self.root, {"M00001": module_record("K00001")})
        original = path.read_bytes()
        entry = flat_entry("M00001")
        for batch in ("", entry + entry, entry.removesuffix("///\n"), flat_entry("M00001", "(K00001")):
            with self.subTest(batch=batch), patch("kolach.metabolism.modules._fetch",
                                                  side_effect=["M00001\tSome name\n", batch]), \
                 patch("kolach.metabolism.modules.time.sleep"), self.assertRaises(ValueError):
                download_kegg_modules(self.root, force_download=True, verbose=False)
            self.assertEqual(path.read_bytes(), original)
            self.assertEqual(list(self.root.iterdir()), [path])

    def test_transient_http_errors_retry_and_fatal_errors_stop(self):
        from urllib.error import HTTPError
        from kolach.metabolism.modules import _fetch

        transient = HTTPError("https://rest.kegg.jp/list/module", 503, "Service Unavailable", {}, None)
        with patch("kolach.metabolism.modules.urlopen",
                   side_effect=[transient, io.BytesIO(b"M00001\tGlycolysis\n")]) as fetch, \
             patch("kolach.metabolism.modules.time.sleep") as sleep:
            self.assertEqual(_fetch("list/module"), "M00001\tGlycolysis\n")
        self.assertEqual(fetch.call_count, 2)
        self.assertEqual([call.args for call in sleep.call_args_list], [(1,)])

        not_found = HTTPError("https://rest.kegg.jp/list/module", 404, "Not Found", {}, None)
        with patch("kolach.metabolism.modules.urlopen", side_effect=not_found) as fetch, \
             patch("kolach.metabolism.modules.time.sleep") as sleep, \
             self.assertRaises(HTTPError):
            _fetch("list/module")
        self.assertEqual(fetch.call_count, 1)
        sleep.assert_not_called()


if __name__ == "__main__":
    unittest.main()
