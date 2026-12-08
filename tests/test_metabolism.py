"""Behavioral tests, including 1,485 pinned AnnoGuild pathway comparisons
(12 calls deliberately corrected; see CORRECTED_CALLS).

Core feature tests require only Python's standard library. The optional workflow
test uses installed Snakemake; existing integration and BRITE tests still use
Kolach's normal pandas/numpy dependencies.
"""
import ast
import csv
import io
import importlib.util
import json
from pathlib import Path
import subprocess
import sys
import tempfile
from types import SimpleNamespace
import unittest
from unittest.mock import patch

from kolach.metabolism import cazy
from kolach.metabolism.evaluate import (
    PathwayRule, evaluate_pathway, expression_tokens, load_rules,
    parse_expression, signature_present,
)
from tests.reference import annoguild_evaluate_6ced9d6 as annoguild
from kolach.metabolism.specialise import (
    add_markers, classify_specialisation, ko_predict_methanogen,
    parse_bool, read_annotations, read_product, specialise,
)
from kolach.run.layout import output_path


ROOT = Path(__file__).resolve().parents[1]

# AnnoGuild calls that kolach's corrected coverage changes, as
# (profile, pathway): kolach call. Every other parity call is unchanged.
CORRECTED_CALLS = {
    ("random_1", "methylotrophic_methanogenesis-h2_dependent"): False,
    ("random_2", "methylotrophic_methanogenesis-h2_independent"): False,
    ("random_3", "mannose_degradation-all"): False,
    ("random_6", "sulfur_redox-dissimilatory_sulfate_reduction"): False,
    ("random_7", "hydrogenotrophic_methanogenesis-all"): False,
    ("random_11", "sulfur_redox-dissimilatory_sulfate_reduction"): False,
    ("random_11", "mannose_degradation-all"): False,
    ("random_11", "Wood_Ljungdahl-acetogen"): False,
    ("random_11", "HPHB_DCHB-HPHB"): False,
    ("random_12", "HPHB_DCHB-DCHB"): False,
    ("random_17", "hydrogenotrophic_methanogenesis-all"): False,
    ("random_17", "acetoclastic_methanogenesis-all"): False,
}


def read_rows(path):
    with open(path, newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


class TestEvaluator(unittest.TestCase):
    def test_frozen_annoguild_scorer_matches_parity_fixture(self):
        fixture = json.loads((ROOT / "tests/fixtures/annoguild_parity.json").read_text())
        rules = load_rules()
        self.assertEqual(len(rules), 55)
        for profile in fixture["profiles"]:
            for rule in rules:
                with self.subTest(profile=profile["name"], pathway=rule.pathway_id):
                    result = annoguild.evaluate_pathway(rule, set(profile["kos"]))
                    self.assertEqual(result["called"], profile["product"][rule.pathway_id])
                    for metric, expected in profile["metrics"][rule.pathway_id].items():
                        if metric == "signature_present" and rule.pathway_id == "nitrogen_redox-comammox":
                            # The old graph merges sibling OR groups under an AND.
                            # Correct strict signature semantics are tested below.
                            continue
                        self.assertAlmostEqual(result[metric], expected)

    def test_calls_match_annoguild_except_corrected_coverage(self):
        fixture = json.loads((ROOT / "tests/fixtures/annoguild_parity.json").read_text())
        rules = load_rules()
        changed = {}
        for profile in fixture["profiles"]:
            for rule in rules:
                called = evaluate_pathway(rule, set(profile["kos"]))["called"]
                if called != profile["product"][rule.pathway_id]:
                    changed[profile["name"], rule.pathway_id] = called
        self.assertEqual(changed, CORRECTED_CALLS)

    def test_boolean_signature_and_precedence(self):
        expression = parse_expression(" (K00001 + K00002), K00003 ")
        self.assertFalse(signature_present(expression, {"K00001"}))
        self.assertTrue(signature_present(expression, {"K00001", "K00002"}))
        self.assertTrue(signature_present(expression, {"K00003"}))

    def test_invalid_definitions(self):
        for definition in ["", "()", "K00001+", "K00001,,K00002", "(K00001", "K00001)", "K00001 K00002", "K00001/2"]:
            with self.subTest(definition=definition), self.assertRaises(ValueError):
                parse_expression(definition)

    def test_partial_reaction_and_absent_reaction_denominator(self):
        # Two of three reactions have some evidence (2/3). KO coverage counts the
        # absent reaction too: two observed KOs out of four required (2/4).
        rule = PathwayRule("example", {"1": parse_expression("K00001+K00002"),
                                      "2": parse_expression("K00003"),
                                      "3": parse_expression("K00004")}, (("1", "2", "3"),), None)
        result = evaluate_pathway(rule, {"K00001", "K00003"}, 2/3, 0.5)
        self.assertTrue(result["called"])
        self.assertAlmostEqual(result["reaction_coverage"], 2/3)
        self.assertAlmostEqual(result["ko_coverage"], 2/4)
        self.assertEqual(result["missing_features"], "K00002;K00004")
        self.assertFalse(evaluate_pathway(rule, {"K00001", "K00003"}, 0.7, 0.6)["called"])

    def test_absent_reaction_counts_its_smallest_alternative(self):
        rule = PathwayRule("example", {"1": parse_expression("K00001"),
                                      "2": parse_expression("(K00002+K00003),K00004")}, (("1", "2"),), None)
        result = evaluate_pathway(rule, {"K00001"})
        self.assertAlmostEqual(result["ko_coverage"], 1/2)
        self.assertEqual(result["missing_features"], "K00002;K00003;K00004")

    def test_finding_a_subunit_never_lowers_coverage(self):
        rule = PathwayRule("example", {"1": parse_expression("K00001"), "2": parse_expression("K00002"),
                                      "3": parse_expression("K00003"),
                                      "4": parse_expression("K00011+K00012+K00013+K00014")},
                           (("1", "2", "3", "4"),), None)
        before = evaluate_pathway(rule, {"K00001", "K00002", "K00003"})
        after = evaluate_pathway(rule, {"K00001", "K00002", "K00003", "K00011"})
        self.assertAlmostEqual(before["ko_coverage"], 3/7)
        self.assertAlmostEqual(after["ko_coverage"], 4/7)

    def test_coverage_is_monotonic_when_evidence_does_not_pick_a_new_alternative(self):
        # Coverage may drop only when a KO is the first evidence for an OR
        # group (choosing its alternative); every other added KO is monotonic.
        import random
        generator = random.Random(7)
        kos = [f"K{i:05d}" for i in range(1, 9)]

        def definition(depth):
            if depth == 0 or generator.random() < 0.4:
                return generator.choice(kos)
            separator = generator.choice("+,")
            return "(" + separator.join(definition(depth - 1) for _ in range(generator.randint(2, 3))) + ")"

        def selects_new_alternative(expression, features, ko):
            if expression.kind == "token":
                return False
            tokens = expression_tokens(expression)
            if expression.kind == "or" and ko in tokens and not tokens & features:
                return True
            return any(selects_new_alternative(child, features, ko) for child in expression.children)

        checked = 0
        for case in range(600):
            reactions = {str(i): parse_expression(definition(2)) for i in range(1, 5)}
            routes = (("1", "2", "3"), ("1", "4"))
            rule = PathwayRule("example", reactions, routes, None)
            features = set(generator.sample(kos, generator.randint(0, 6)))
            extra = generator.choice(kos)
            if any(selects_new_alternative(expression, features, extra)
                   for expression in reactions.values()):
                continue
            checked += 1
            before = evaluate_pathway(rule, features)
            after = evaluate_pathway(rule, features | {extra})
            with self.subTest(case=case):
                self.assertLessEqual(before["called"], after["called"])
                if not after["called"]:
                    # Uncalled pathways report their highest KO coverage. A newly
                    # called one may report a passing route with lower coverage.
                    self.assertLessEqual(before["ko_coverage"], after["ko_coverage"])
        self.assertGreater(checked, 300)

    def test_evidenced_reaction_is_scored_on_its_evidenced_alternative(self):
        rule = PathwayRule("example", {"1": parse_expression("K00001"),
                                      "2": parse_expression("K00148,(K03396+K00121+K01070)")},
                           (("1", "2"),), None)
        result = evaluate_pathway(rule, {"K00001", "K00121"})
        self.assertAlmostEqual(result["ko_coverage"], 2/4)
        self.assertEqual(result["missing_features"], "K01070;K03396")
        self.assertAlmostEqual(evaluate_pathway(rule, {"K00001"})["ko_coverage"], 1/2)
        self.assertEqual(evaluate_pathway(rule, {"K00001"})["missing_features"], "K00121;K00148;K01070;K03396")

    def test_first_evidence_for_a_larger_alternative_can_lower_coverage(self):
        # Deliberate: K00011 shows the genome uses the five-subunit complex.
        rule = PathwayRule("example", {"1": parse_expression("K00001"),
                                      "2": parse_expression("(K00011+K00012+K00013+K00014+K00015),K00016")},
                           (("1", "2"),), None)
        self.assertAlmostEqual(evaluate_pathway(rule, {"K00001"})["ko_coverage"], 1/2)
        self.assertAlmostEqual(evaluate_pathway(rule, {"K00001", "K00011"})["ko_coverage"], 2/6)

    def test_absent_or_group_inside_and_stays_missing(self):
        # Glycine cleavage-style reaction: H + (P pair, P) + T + L, with no P.
        rule = PathwayRule("example", {"1": parse_expression("K02437+(K00282+K00283,K00281)+K00605+K00382")},
                           (("1",),), None)
        result = evaluate_pathway(rule, {"K02437", "K00605", "K00382"})
        self.assertAlmostEqual(result["reaction_coverage"], 1)
        self.assertAlmostEqual(result["ko_coverage"], 3/4)
        self.assertEqual(result["ko_coverage_route"], "1")
        self.assertEqual(result["missing_features"], "K00281;K00282;K00283")
        self.assertTrue(result["called"])
        self.assertEqual(annoguild.evaluate_pathway(rule, {"K02437", "K00605", "K00382"})["ko_coverage"], 0)

    def test_repeated_kos_count_per_reaction(self):
        rule = PathwayRule("example", {"1": parse_expression("K00001+K00002"),
                                      "2": parse_expression("K00001+K00003+K00004")}, (("1", "2"),), None)
        self.assertAlmostEqual(evaluate_pathway(rule, {"K00001"})["ko_coverage"], 2/5)

    def test_signature_blocks_otherwise_complete_pathway(self):
        rule = PathwayRule("example", {"1": parse_expression("K00001")}, (("1",),), parse_expression("K00002"))
        self.assertFalse(evaluate_pathway(rule, {"K00001"})["called"])

    def test_signature_sibling_or_groups_are_independent(self):
        expression = parse_expression("(K00001,K00002)+(K00003,K00004)")
        self.assertFalse(signature_present(expression, {"K00001"}))
        self.assertTrue(signature_present(expression, {"K00001", "K00003"}))

    def test_both_coverages_come_from_one_route(self):
        # Route 1+2+3+4 has every reaction but a 1/5 complex (KO coverage 4/8);
        # route 6+7+8 has full KO support for one of three reactions. AnnoGuild
        # combined the first route's reaction coverage with the second's KOs.
        rule = PathwayRule("example", {"1": parse_expression("K00001"), "2": parse_expression("K00002"),
                                      "3": parse_expression("K00003"),
                                      "4": parse_expression("K00041+K00042+K00043+K00044+K00045"),
                                      "6": parse_expression("K00006"), "7": parse_expression("K00007"),
                                      "8": parse_expression("K00008")},
                           (("1", "2", "3", "4"), ("6", "7", "8")), None)
        features = {"K00001", "K00002", "K00003", "K00041", "K00006"}
        self.assertTrue(annoguild.evaluate_pathway(rule, features)["called"])
        result = evaluate_pathway(rule, features)
        self.assertFalse(result["called"])
        self.assertEqual((result["reaction_coverage"], result["ko_coverage"]), (1, 0.5))
        self.assertEqual(result["ko_coverage_route"], "1+2+3+4")

    def test_passing_route_is_reported(self):
        rule = PathwayRule("example", {"1": parse_expression("K00001+K00002+K00003"),
                                      "2": parse_expression("K00004+K00005+K00006"),
                                      "3": parse_expression("K00007"),
                                      "4": parse_expression("K00008")}, (("1", "2"), ("3", "4")), None)
        result = evaluate_pathway(rule, {"K00001", "K00004", "K00007", "K00008"})
        self.assertTrue(result["called"])
        self.assertEqual((result["reaction_coverage"], result["ko_coverage"]), (1, 1))
        self.assertEqual(result["ko_coverage_route"], "3+4")
        self.assertFalse(evaluate_pathway(rule, {"K00001", "K00004", "K00007"})["called"])

    def test_passing_route_with_highest_ko_coverage_is_reported(self):
        rule = PathwayRule("example", {"1": parse_expression("K00001"),
                                      "2": parse_expression("K00002+K00003+K00004"),
                                      "3": parse_expression("K00005")}, (("1", "2"), ("3",)), None)
        result = evaluate_pathway(rule, {"K00001", "K00002", "K00003", "K00005"})
        self.assertTrue(result["called"])
        self.assertEqual(result["ko_coverage_route"], "3")


class TestClassifier(unittest.TestCase):
    def test_primary_guilds(self):
        cases = [
            ({}, set(), ""),
            ({"hydrogenotrophic_methanogenesis-all": True}, set(), "methanogen"),
            ({"methylotrophic_methanogenesis-h2_dependent": True}, set(), "methanogen"),
            ({"methylotrophic_methanogenesis-h2_independent": True}, set(), "methanogen"),
            ({"carbon_redox-dissimilatory_methanotrophy": True}, {"K109440"}, "methanotroph"),
            ({"Wood_Ljungdahl-acetogen": True}, set(), "homoacetogen"),
            ({"CAZy-A": True, "CAZy-B": True, "CAZy-C": True, "a_degradation": True,
              "b_degradation": True, "c_degradation": True}, set(), "generalist"),
            ({"ethanol_fermentation-all": True, "lactate_fermentation-all": True}, set(), "fermenter"),
            ({"CAZy-Starch": True}, set(), "macromolecule_degrader"),
            ({"fructose_degradation-all": True}, set(), "monomer_degrader"),
        ]
        for calls, kos, expected in cases:
            with self.subTest(expected=expected):
                self.assertEqual(classify_specialisation(calls, kos)["specialisation"], expected)

    def test_corrected_methyltransferase_literals(self):
        for ko in ["K04480", "K14082"]:
            self.assertTrue(ko_predict_methanogen({"K00399", "K16183", ko}))
        self.assertFalse(ko_predict_methanogen({"K00399", "K16183"}))

    def test_methanotrophy_exclusion_covers_pathway_branch(self):
        calls = {"hydrogenotrophic_methanogenesis-all": True,
                 "carbon_redox-dissimilatory_methanotrophy": True}
        self.assertEqual(classify_specialisation(calls, {"K109440"})["specialisation"], "methanotroph")

    def test_nitrogen_and_sulfur_priority(self):
        calls = {"nitrogen_redox-comammox": True, "nitrogen_redox-nitrogen_fixation": True,
                 "sulfur_redox-dissimilatory_sulfate_reduction": True,
                 "sulfur_redox-dissimilatory_sulfur_oxidation": True}
        labels = classify_specialisation(calls, set())
        self.assertEqual(labels["nitrogen_specialisation"], "comammox")
        self.assertEqual(labels["sulfur_specialisation"], "sulfate_reducer")

    def test_explicit_booleans(self):
        self.assertFalse(parse_bool("False"))
        self.assertTrue(parse_bool("True"))
        self.assertEqual(classify_specialisation({"CAZy-A": "False"}, set())["specialisation"], "")
        with self.assertRaises(ValueError):
            parse_bool("0.6")

    def test_against_corrected_original_classifier(self):
        # Execute the original classifier functions/constants, correcting only
        # the documented comma, pathway names, and precedence defects. pd.Series
        # is a dictionary-returning adapter because no pandas operation is used
        # inside these functions; all original control flow remains unchanged.
        source = (ROOT / "tests/fixtures/legacy_calculate_specialisation.py").read_text()
        source = source.replace('"K04480"                            #', '"K04480",                           #')
        source = source.replace('"methylotrophic_methanogenesis-h2_dep"', '"methylotrophic_methanogenesis-h2_dependent"')
        source = source.replace('"methylotrophic_methanogenesis-h2_indep"', '"methylotrophic_methanogenesis-h2_independent"')
        source = source.replace('any(p in called for p in [', '(any(p in called for p in [')
        source = source.replace('or row["ko_methanogen"]', 'or row["ko_methanogen"])')
        nodes = [node for node in ast.parse(source).body
                 if isinstance(node, ast.Assign) or isinstance(node, ast.FunctionDef)
                 and node.name in {"ko_predict_methanogen", "ko_predict_fdh", "classify_specialisation"}]
        namespace = {"pd": SimpleNamespace(Series=lambda values: values)}
        exec(compile(ast.Module(body=nodes, type_ignores=[]), "<corrected AnnoGuild classifier>", "exec"), namespace)
        fixture = json.loads((ROOT / "tests/fixtures/annoguild_parity.json").read_text())
        for profile in fixture["profiles"]:
            kos = set(profile["kos"])
            row = {**profile["product"], "ko_methanogen": namespace["ko_predict_methanogen"](kos),
                   "ko_fdh": namespace["ko_predict_fdh"](kos)}
            expected = {key: value if value is not None else "" for key, value in namespace["classify_specialisation"](row).items()}
            with self.subTest(profile=profile["name"]):
                self.assertEqual(classify_specialisation(profile["product"], kos), expected)


class TestInputsAndOutputs(unittest.TestCase):
    def setUp(self):
        self.directory = tempfile.TemporaryDirectory()
        self.addCleanup(self.directory.cleanup)
        self.tmp = Path(self.directory.name)

    def write(self, name, text):
        path = self.tmp / name
        path.write_text(text, encoding="utf-8")
        return path

    def test_golden_example_outputs(self):
        paths = specialise(ROOT / "examples/specialisation/annotations.tsv", self.tmp,
                           markers=ROOT / "examples/specialisation/markers.tsv",
                           cazy_product=ROOT / "examples/specialisation/cazy_product.tsv")
        for name in ["product", "specialisations"]:
            expected = ROOT / "examples/specialisation/expected" / paths[name].name
            self.assertEqual(paths[name].read_bytes(), expected.read_bytes())

    def test_single_genome_and_ambiguous_alternatives(self):
        table = self.write("a.tsv", "gene_id\taccepted_ko\talternative_kos\ng1\t-\tK00844\n")
        paths = specialise(table, self.tmp / "out", genome_id="MAG")
        _, rows = read_product(paths["product"])
        self.assertFalse(rows["MAG"]["fructose_degradation-all"])
        self.assertEqual(list(rows), ["MAG"])
        with self.assertRaises(ValueError):
            read_annotations(table)

    def test_unannotated_and_inventory_only_genomes(self):
        table = self.write("a.tsv", "gene_id\taccepted_ko\ng1\t-\n")
        mapping = self.write("map.tsv", "gene_id\tgenome\ng1\tMAG1\ng2\tMAG2\n")
        paths = specialise(table, self.tmp / "out", gene_genome_map=mapping)
        self.assertEqual(list(read_product(paths["product"])[1]), ["MAG1", "MAG2"])
        empty = self.write("empty.tsv", "gene_id\taccepted_ko\n")
        paths = specialise(empty, self.tmp / "empty", genome_id="MAG")
        self.assertEqual(list(read_product(paths["product"])[1]), ["MAG"])

    def test_missing_duplicate_and_invalid_input(self):
        cases = ["gene_id\taccepted_ko\tgenome\ng1\tK00844\tMAG\ng1\t-\tMAG\n",
                 "gene_id\taccepted_ko\tgenome\ng1\tK0084400\tMAG\n",
                 "gene_id\taccepted_ko\tgenome\ng1\tK00844,K00399\tMAG\n",
                 "gene_id\taccepted_ko\tgenome\ng1\t-\t\n",
                 "gene_id\taccepted_ko\tgenome\ng1\t-\n"]
        for text in cases:
            with self.subTest(text=text), self.assertRaises(ValueError):
                read_annotations(self.write("a.tsv", text))

    def test_mapping_checks(self):
        table = self.write("a.tsv", "gene_id\taccepted_ko\ng1\t-\n")
        for text in ["gene_id\tgenome\ng2\tMAG\n", "gene_id\tgenome\ng1\tMAG\ng1\tOTHER\n"]:
            with self.subTest(text=text), self.assertRaises(ValueError):
                read_annotations(table, gene_genome_map=self.write("map.tsv", text))

    def test_markers_replace_parent_and_avoid_reverse_dsr_substring_bug(self):
        genomes = {"MAG": {"g1": {"K10944"}, "g2": {"K11180"}}}
        add_markers(genomes, self.write("m.tsv", "gene_id\tfeature\ng1\tmarker:amoA\ng2\trdsrA\n"))
        self.assertEqual(genomes["MAG"]["g1"], {"K109441"})
        self.assertEqual(genomes["MAG"]["g2"], {"K111801"})

    def test_markers_reject_conflicts_unknown_genes_and_ambiguous_ids(self):
        for text in ["gene_id\tfeature\ng1\tpmoA\ng1\tamoA\n",
                     "gene_id\tfeature\nunknown\tpmoA\n", "gene_id\tfeature\ng1\tunknown\n"]:
            with self.subTest(text=text), self.assertRaises(ValueError):
                add_markers({"MAG": {"g1": {"K10944"}}}, self.write("m.tsv", text))
        with self.assertRaises(ValueError):
            add_markers({"MAG": {"g1": set()}, "OTHER": {"g1": set()}}, self.write("m.tsv", "gene_id\tfeature\ng1\tpmoA\n"))

    def test_graftm_table_uses_only_refined_rows_and_alternative_markers_are_added(self):
        genomes = {"MAG": {"g1": {"K10944"}, "g2": {"K00001"}, "g3": {"K11180"}}}
        table = self.write("m.tsv", "gene_id\tpackage\tgate_ko\tgate_source\tplacement\tmarker\tfeature\tstatus\tunresolved_reason\n"
                           "g1\tamoA_pmoA\tK10944\taccepted\tRoot; pmoA_Mixed\tpmoA\tK109440\trefined\t\n"
                           "g2\tdsrA\tK11180\talternative\tRoot; rdsrA; Chlorobi\trdsrA\tK111801\trefined\t\n"
                           "g3\tdsrA\tK11180\taccepted\tRoot\t\t\tunresolved\troot_placement\n")
        add_markers(genomes, table)
        self.assertEqual(genomes["MAG"]["g1"], {"K109440"})
        # A marker confirmed from an alternative KO sits beside the accepted call.
        self.assertEqual(genomes["MAG"]["g2"], {"K00001", "K111801"})
        # Unresolved placements change nothing.
        self.assertEqual(genomes["MAG"]["g3"], {"K11180"})

    def test_cazy_rules_and_matching(self):
        rules = cazy.load_cazy_rules()
        # 23 common rules plus 25 from the gut, aquatic and eng_sys sheets.
        self.assertEqual(len(rules), 48)
        self.assertEqual(len(cazy.POLYMER_GROUPS), 16)
        # The aquatic sheet omits the EC: prefix; it is normalised on load.
        self.assertIn("GH16;EC:3.2.1.81", rules["Agarose"])
        self.assertEqual(cazy.normalise("pl24;4.2.2.-"), "PL24;EC:4.2.2.-")
        self.assertEqual(rules["Mucin-O-glycan"], frozenset({"GH101;EC:3.2.1.97", "GH109;EC:3.2.1.49",
                                                              "GH129;EC:3.2.1.49", "GH89;EC:3.2.1.50"}))
        grouped = {alias for aliases in cazy.POLYMER_GROUPS.values() for alias in aliases}
        self.assertTrue(grouped <= set(rules))
        for reported_only in ("Human milk oligosaccharide", "Sialic-acid-release", "Agarose-Associated"):
            self.assertNotIn(reported_only, grouped)
        # Peptidoglycan lytic enzymes are housekeeping; reported but not counted.
        self.assertNotIn("Microbially-derived", {a for aliases in cazy.POLYMER_GROUPS.values() for a in aliases})
        # Signature uniqueness spans every substrate: GH18;EC:3.2.1.200 is in
        # Chitin and Chitooligosaccharides, so it is not a signature.
        signatures = cazy.signature_pairs(rules)
        self.assertNotIn("GH18;EC:3.2.1.200", signatures)
        self.assertNotIn("GH23;EC:3.2.1.14", signatures)  # Low-matching family.
        self.assertIn("GH13;EC:3.2.1.1", rules["StarchGlycogen"])
        self.assertEqual(cazy.gene_pairs("GH13;EC:3.2.1.1|gt2;ec:2.4.1.n2"), {"GH13;EC:3.2.1.1", "GT2;EC:2.4.1.N2"})
        self.assertEqual(cazy.gene_pairs("-"), set())
        with self.assertRaises(ValueError):
            cazy.gene_pairs("GH13")
        products, signature_products, details = cazy.call_substrates({
            "A": {"g1": {"GH13;EC:3.2.1.1"}, "g2": {"GH9;EC:3.2.1.4"}, "g3": {"GH101;EC:3.2.1.97"},
                  "g4": {"GH16;EC:3.2.1.81"}, "g5": {"GH117;EC:3.2.1.159"}},
            # A partial EC matches only the same partial EC; family alone is not enough.
            "B": {"g1": {"GH13;EC:3.2.1.-"}, "g2": {"GH5;EC:3.2.1.4"}},
        }, rules)
        self.assertTrue(products["A"]["CAZy-Starch_glycogen"])
        self.assertTrue(products["A"]["CAZy-Cellulose"])
        self.assertTrue(products["A"]["CAZy-Mucin"])
        self.assertTrue(products["A"]["CAZy-Red_algal_galactans"])
        # An oligomer-only enzyme (neoagarobiose hydrolase) is reported, not counted.
        oligo = next(row for row in details if row["genome"] == "A" and row["substrate"] == "CAZy_other-Agarose-Associated")
        self.assertTrue(oligo["called"])
        self.assertFalse(oligo["counts_toward_guild"])
        self.assertFalse(any(products["B"].values()))
        self.assertEqual(set(products["A"]), set(cazy.POLYMER_GROUPS))
        starch = next(row for row in details if row["genome"] == "A" and row["substrate"] == "CAZy-Starch_glycogen")
        self.assertEqual((starch["genes"], starch["matched_pairs"]), ("g1", "GH13;EC:3.2.1.1"))
        self.assertTrue(any(row["substrate"].startswith("CAZy_other-") and not row["counts_toward_guild"]
                            for row in details))
        self.assertEqual(set(signature_products["A"]), set(cazy.POLYMER_GROUPS))

    def test_specialise_with_dbcan_cazy_reaches_generalist(self):
        degradation = [rule for rule in load_rules() if "degradation" in rule.pathway_id][:3]
        kos = sorted({ko for rule in degradation for expression in rule.reactions.values()
                      for ko in expression_tokens(expression) if len(ko) == 6})
        rows = [f"k{i}\t{ko}\t-" for i, ko in enumerate(kos)]
        rows += ["c1\t-\tGH13;EC:3.2.1.1", "c2\t-\tGH9;EC:3.2.1.4", "c3\t-\tGH18;EC:3.2.1.14"]
        table = self.write("a.tsv", "gene_id\taccepted_ko\tdbcan_family_ec\n" + "\n".join(rows) + "\n")
        paths = specialise(table, self.tmp / "out", genome_id="MAG", cazy_from_dbcan=True)
        _, product = read_product(paths["product"])
        self.assertTrue(product["MAG"]["CAZy-Chitin"])
        self.assertEqual(sum(value for name, value in product["MAG"].items() if name.startswith("CAZy")), 3)
        self.assertIn("MAG\tgeneralist", paths["specialisations"].read_text())
        assessment = read_rows(paths["assessment"])[0]
        # All three pairs are unique to one substrate, so the signature-only
        # comparison agrees; a shared pair (GH18;EC:3.2.1.200) would not count.
        self.assertEqual(assessment["specialisation_cazy_signature_only"], "generalist")
        shared = self.write("s.tsv", "gene_id\taccepted_ko\tdbcan_family_ec\n" + "\n".join(rows[:-1])
                            + "\nc3\t-\tGH18;EC:3.2.1.200\n")
        paths = specialise(shared, self.tmp / "shared", genome_id="MAG", cazy_from_dbcan=True)
        assessment = read_rows(paths["assessment"])[0]
        self.assertIn("MAG\tgeneralist", paths["specialisations"].read_text())
        self.assertNotEqual(assessment["specialisation_cazy_signature_only"], "generalist")
        self.assertIn("dbcan", paths["assessment"].read_text())
        self.assertTrue(paths["cazy"].is_file())
        # A genome present only in the gene/genome map is assessed with no evidence.
        mapping = self.write("map.tsv", "gene_id\tgenome\n" + "".join(
            f"{row.split(chr(9))[0]}\tMAG\n" for row in rows) + "ghost\tEMPTY\n")
        paths = specialise(table, self.tmp / "mapped", gene_genome_map=mapping, cazy_from_dbcan=True)
        _, product = read_product(paths["product"])
        self.assertEqual(sorted(product), ["EMPTY", "MAG"])
        self.assertFalse(any(product["EMPTY"].values()))
        with self.assertRaisesRegex(ValueError, "dbcan_family_ec"):
            specialise(self.write("b.tsv", "gene_id\taccepted_ko\ng1\t-\n"), self.tmp / "b",
                       genome_id="MAG", cazy_from_dbcan=True)
        with self.assertRaises(ValueError):
            specialise(table, self.tmp / "c", genome_id="MAG", cazy_from_dbcan=True,
                       cazy_product=self.write("c.tsv", "genome\tCAZy-A\nMAG\tTrue\n"))

    def test_graftm_exclusion_removes_accepted_gate_ko(self):
        genomes = {"MAG": {"m1": {"K16157"}, "m2": {"K16157"}, "m3": {"K00001"}}}
        table = self.write("m.tsv", "gene_id\tpackage\tgate_ko\tgate_source\tplacement\tmarker\tfeature\tstatus\tunresolved_reason\n"
                           "m1\tmmoX_sMMO\tK16157\taccepted\tRoot; Homologues_mmoX\t\t\texcluded\toutgroup_homologue\n"
                           "m2\tmmoX_sMMO\tK16157\taccepted\tRoot\t\t\tunresolved\troot_placement\n"
                           "m3\tmmoX_sMMO\tK16157\talternative\tRoot; Homologues_mmoX\t\t\texcluded\toutgroup_homologue\n")
        add_markers(genomes, table)
        # An sHMO homologue is not mmoX; an unresolved placement keeps the accepted KO.
        self.assertEqual(genomes["MAG"], {"m1": set(), "m2": {"K16157"}, "m3": {"K00001"}})

    def test_unrefined_gate_gene_makes_refinement_unresolved(self):
        annotations = self.write("a.tsv", "gene_id\taccepted_ko\ng1\tK10944\ng2\tK10945\n")
        markers = self.write("m.tsv", "gene_id\tpackage\tgate_ko\tgate_source\tplacement\tmarker\tfeature\tstatus\tunresolved_reason\n"
                             "g1\tamoA_pmoA\tK10944\taccepted\tRoot\t\t\tunresolved\troot_placement\n"
                             "g2\tamoB_pmoB\tK10945\taccepted\t\t\t\tnot_placed\tno_graftm_hit\n")
        paths = specialise(annotations, self.tmp / "out", genome_id="MAG", markers=markers)
        rows = {r["pathway"]: r["assessment"] for r in read_rows(paths["pathways"])}
        self.assertEqual(rows["carbon_redox-dissimilatory_methanotrophy"], "unresolved_refinement")
        self.assertEqual(rows["sulfur_redox-dissimilatory_sulfate_reduction"], "not_detected")
        assessment = read_rows(paths["assessment"])[0]
        self.assertEqual((assessment["graftm_unresolved"], assessment["graftm_not_placed"]), ("1", "1"))
        # A protein already refined by its accepted package, with an unplaced
        # alternative, leaves nothing unresolved.
        annotations = self.write("b.tsv", "gene_id\taccepted_ko\talternative_kos\ng1\tK00370\tK00371\n")
        markers = self.write("n.tsv", "gene_id\tpackage\tgate_ko\tgate_source\tplacement\tmarker\tfeature\tstatus\tunresolved_reason\n"
                             "g1\tnarG_nxrA\tK00370\taccepted\tRoot; NarG_Mixed\tnarG\tK003700\trefined\t\n"
                             "g1\tnarH_nxrB\tK00371\talternative\t\t\t\tnot_placed\tno_graftm_hit\n")
        paths = specialise(annotations, self.tmp / "out2", genome_id="MAG", markers=markers)
        rows = {r["pathway"]: r["assessment"] for r in read_rows(paths["pathways"])}
        self.assertNotIn("unresolved_refinement", rows.values())

    def test_import_existing_product_and_cazy(self):
        annotation = self.write("a.tsv", "gene_id\tko_id\tgenome\ng1\tK109440\tMAG\n")
        product = self.write("p.tsv", "#genome\tcarbon_redox-dissimilatory_methanotrophy\tCAZy-A\nMAG\tTrue\tFalse\n")
        paths = specialise(annotation, self.tmp / "out", ko_column="ko_id", product_table=product)
        self.assertIn("MAG\tmethanotroph\tNone detected\t\n", paths["specialisations"].read_text())
        self.assertEqual(len(paths["pathways"].read_text().splitlines()), 1)
        bad_cazy = self.write("c.tsv", "genome\tCAZy-A\nOTHER\tTrue\n")
        with self.assertRaises(ValueError):
            specialise(annotation, self.tmp / "bad", ko_column="ko_id", cazy_product=bad_cazy)

    def test_unassessed_evidence_is_separate_from_legacy_schema(self):
        paths = specialise(self.write("a.tsv", "gene_id\taccepted_ko\ng1\t-\n"), self.tmp / "out", genome_id="MAG")
        self.assertEqual(paths["specialisations"].read_text().splitlines()[0],
                         "genome\tspecialisation\tnitrogen_specialisation\tsulfur_specialisation")
        self.assertIn("unassessed", paths["assessment"].read_text())
        self.assertIn("unresolved_refinement", paths["pathways"].read_text())

    def test_custom_rules_and_threshold_validation(self):
        reactions = self.write("r.tsv", "pathway\treaction_id\tdefinition\nexample\t1\tK00844\n")
        pathways = self.write("p.tsv", "pathway\tsubpathway\treaction\tsignature_definition\nexample\tall\t1\t\n")
        paths = specialise(self.write("a.tsv", "gene_id\taccepted_ko\ng1\tK00844\n"), self.tmp / "out",
                           genome_id="MAG", reactions_file=reactions, pathways_file=pathways)
        self.assertIn("MAG\tTrue", paths["product"].read_text())
        for threshold in [-1, 2, float("nan"), float("inf")]:
            with self.subTest(threshold=threshold), self.assertRaises(ValueError):
                specialise("unused", self.tmp, reaction_threshold=threshold)
        pathways.write_text("pathway\tsubpathway\treaction\tsignature_definition\nexample\tall\t2\t\n")
        with self.assertRaises(ValueError):
            load_rules(reactions, pathways)

    def test_specialise_cli_reruns_from_annotation_dir(self):
        from kolach.cli import main
        directory = self.tmp / "results"
        directory.mkdir()
        ann_path = output_path(directory, "kolach_annotations.tsv")
        ann_path.parent.mkdir(parents=True, exist_ok=True)
        ann_path.write_text(
            "gene_id\taccepted_ko\talternative_kos\tdbcan_family_ec\ng1\tK10944\t-\tGH13;EC:3.2.1.1\n")
        rerun = self.tmp / "rerun"
        argv = ["kolach", "specialise", "--annotation-dir", str(directory), "--output-dir", str(rerun)]
        with patch.object(sys, "argv", argv), patch("sys.stderr", new_callable=io.StringIO), \
                self.assertRaises(SystemExit) as error:
            main()  # No GraftM table yet: a runtime error, exit 1.
        self.assertEqual(error.exception.code, 1)
        markers_path = output_path(directory, "kolach_graftm_markers.tsv")
        markers_path.parent.mkdir(parents=True, exist_ok=True)
        markers_path.write_text(
            "gene_id\tpackage\tgate_ko\tgate_source\tplacement\tmarker\tfeature\tstatus\tunresolved_reason\ng1\tamoA_pmoA\tK10944\taccepted\tRoot; pmoA_Mixed\tpmoA\tK109440\trefined\t\n")
        with patch.object(sys, "argv", argv), patch("sys.stderr", new_callable=io.StringIO), \
                self.assertRaises(SystemExit) as error:
            main()  # No recorded genome and none given.
        self.assertEqual(error.exception.code, 1)
        meta_path = output_path(directory, "kolach_specialisation_metadata.json")
        meta_path.parent.mkdir(parents=True, exist_ok=True)
        meta_path.write_text(json.dumps({"genome_id": "MAG"}))
        with patch.object(sys, "argv", argv), patch("sys.stdout", new_callable=io.StringIO):
            main()  # Reuses the recorded genome.
        _, product = read_product(rerun / "kolach_product_refined.tsv")
        self.assertTrue(product["MAG"]["CAZy-Starch_glycogen"])
        self.assertFalse((directory / "kolach_product_refined.tsv").exists())
        # Multi-genome run: embedded genome column + combined markers in metabolism/.
        multi = self.tmp / "multi_results"
        multi.mkdir()
        multi_ann = output_path(multi, "kolach_annotations.tsv")
        multi_ann.parent.mkdir(parents=True, exist_ok=True)
        multi_ann.write_text(
            "gene_id\tgenome\tsource_gene_id\taccepted_ko\talternative_kos\tdbcan_family_ec\n"
            "A__g1\tA\tg1\tK10944\t-\tGH13;EC:3.2.1.1\n"
            "B__g1\tB\tg1\t-\t-\t-\n"
        )
        multi_markers = output_path(multi, "kolach_graftm_markers.tsv")
        multi_markers.parent.mkdir(parents=True, exist_ok=True)
        multi_markers.write_text(
            "gene_id\tgenome\tsource_gene_id\tpackage\tgate_ko\tgate_source\tplacement\tmarker\tfeature\tstatus\tunresolved_reason\n"
            "A__g1\tA\tg1\tamoA_pmoA\tK10944\taccepted\tRoot; pmoA_Mixed\tpmoA\tK109440\trefined\t\n"
        )
        multi_meta = output_path(multi, "kolach_specialisation_metadata.json")
        multi_meta.write_text(json.dumps({"genome_id": None, "genome_column": "genome"}))
        multi_rerun = self.tmp / "multi_rerun"
        with patch.object(sys, "argv", ["kolach", "specialise", "--annotation-dir", str(multi),
                                        "--output-dir", str(multi_rerun)]), patch("sys.stdout", new_callable=io.StringIO):
            main()
        _, multi_product = read_product(multi_rerun / "kolach_product_refined.tsv")
        self.assertEqual(set(multi_product), {"A", "B"})
        self.assertTrue(multi_product["A"]["CAZy-Starch_glycogen"])
        self.assertFalse(multi_product["B"]["CAZy-Starch_glycogen"])
        for argv in [["kolach", "annotate", "--protein-fasta", "a.faa", "--database-dir", "db", "--genome-id", "X"],
                     ["kolach", "annotate", "--protein-fasta", "a.faa", "--database-dir", "db",
                      "--add-specialisations", "--markers", "m.tsv"],
                     ["kolach", "specialise", "--annotation-dir", "d"],
                     ["kolach", "specialise", "--annotation-dir", "d", "--output-dir", "d"],
                     ["kolach", "specialise", "--annotation-dir", "d", "--output-dir", "o", "--ko-threshold", "nan"]]:
            with self.subTest(argv=argv), patch.object(sys, "argv", argv), \
                    patch("sys.stderr", new_callable=io.StringIO), self.assertRaises(SystemExit) as error:
                main()
            self.assertEqual(error.exception.code, 2)

    def test_gene_genome_map_checked_before_searches(self):
        from kolach.cli import check_gene_genome_map
        mapping = self.write("map.tsv", "gene_id\tgenome\ng1\tA\n")
        check_gene_genome_map(mapping, ["g1"])
        with self.assertRaisesRegex(ValueError, "no genome"):
            check_gene_genome_map(mapping, ["g1", "g2"])
        for text in ["gene_id\tgenome\ng1\tA\ng1\tB\n", "gene_id\tgenome\n\tA\ng1\tA\n"]:
            with self.subTest(text=text), self.assertRaisesRegex(ValueError, "duplicate"):
                check_gene_genome_map(self.write("bad.tsv", text), ["g1"])

    def test_annotate_config_for_specialisations(self):
        from kolach.cli import annotate_config, build_parser
        parse = build_parser().parse_args
        config = annotate_config(parse(["annotate", "--protein-fasta", "dir/MAG_7.faa.gz", "--database-dir", "db",
                                        "--databases", "kofam", "--add-specialisations"]))
        self.assertIs(config["add_specialisations"], True)
        self.assertEqual(config["genome_id"], "MAG_7")
        self.assertEqual(config["databases"], ["kofam", "dbcan"])
        config = annotate_config(parse(["annotate", "--protein-fasta", "a.faa", "--database-dir", "db",
                                        "--databases", "dbcan", "kofam", "--add-specialisations",
                                        "--genome-id", "001"]))
        # The JSON config file keeps the ID a string.
        self.assertEqual(json.loads(json.dumps(config))["genome_id"], "001")
        self.assertEqual(config["databases"], ["dbcan", "kofam"])
        config = annotate_config(parse(["annotate", "--protein-fasta", "a.faa", "--database-dir", "db",
                                        "--add-specialisations", "--gene-genome-map", "map.tsv"]))
        self.assertNotIn("genome_id", config)
        self.assertEqual(config["gene_genome_map"], "map.tsv")
        self.assertNotIn("genome_id", annotate_config(parse(["annotate", "--protein-fasta", "a.faa",
                                                             "--database-dir", "db"])))

    def test_genome_name_from_fasta(self):
        from kolach.cli import genome_name
        for path, expected in [("x/MAG1.faa", "MAG1"), ("MAG1.faa.gz", "MAG1"), ("bin.001.fasta", "bin.001"),
                               ("bin.001", "bin.001"), ("001.FA", "001"), ("genes", "genes")]:
            self.assertEqual(genome_name(path), expected)


@unittest.skipUnless(importlib.util.find_spec("snakemake"), "Snakemake is not installed")
class TestSpecialisationWorkflow(unittest.TestCase):
    def test_full_dag_with_graftm_and_dbcan_stand_ins(self):
        """Real Snakemake DAG: KOfam table + dbCAN + GraftM stand-ins -> guilds."""
        from tests.test_dbcan import native_fixture
        from tests.test_graftm import fake_packages, install_fake_tools
        from tests.test_kegg_modules import SIGNATURE, module_record, write_fixture_cache
        from kolach.methods import dbcan
        import os
        with tempfile.TemporaryDirectory() as directory:
            work = Path(directory)
            bindir = install_fake_tools(work / "bin")
            dbcan_stub = """#!/usr/bin/env python3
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
            for name in ["run_dbcan", "hmmstat", "diamond"]:
                (bindir / name).write_text(dbcan_stub)
                (bindir / name).chmod(0o755)
            native = work / "native"
            native_fixture(native)
            database = work / "database"
            (database / "dbcan").mkdir(parents=True)
            for name in dbcan.ASSETS:
                (database / "dbcan" / name).write_text("fixture")
            (database / "dbcan" / "fam-substrate-mapping.tsv").write_text(
                "Family\tSubstrate_curated\tEC_Number\nGH13\tstarch\t3.2.1.1\n")
            fake_packages(database / "graftm")
            module_records = {"M00001": module_record("K10944"),
                              "M00002": module_record("M00001", module_class=SIGNATURE)}
            write_fixture_cache(database, module_records)
            (database / "graftm" / "manifest.json").write_text(json.dumps({"bundle_version": "test"}))
            (database / "graftm" / ".download_complete").touch()
            (database / "kofam").mkdir()
            (database / "kofam" / "profiles.hmm").write_text("fixture")
            (database / "kofam" / "ko_list").write_text("knum\tdefinition\nK10944\tpmoA\n")
            fasta = work / "001.faa"
            fasta.write_text(">001\nMAAA\n")
            out = work / "results"
            (out / "tools/kofam").mkdir(parents=True)
            # Captured KOfam call: the shared pmoA/amoA KO, later refined by GraftM.
            (out / "tools/kofam/annotations.tsv").write_text(
                "gene_id\tko\tassignment\tbit_score\te_value\tthreshold\tscore_type\n"
                "001\tK10944\tthreshold\t150\t1e-20\t100\tfull\n")
            env = {**os.environ, "PATH": f"{bindir}{os.pathsep}{os.environ['PATH']}",
                   "DBCAN_FIXTURE": str(native), "PYTHONPATH": str(ROOT / "src"),
                   "XDG_CACHE_HOME": str(work / "cache"),
                   "GRAFTM_PLACEMENTS": json.dumps({"amoA_pmoA": {"MAAA": "Root; pmoA_Mixed"}})}
            command = [sys.executable, "-m", "kolach.cli", "annotate", "--databases", "kofam",
                       "--protein-fasta", str(fasta), "--database-dir", str(database),
                       "--output-dir", str(out), "--add-specialisations", "--keep-tool-outputs"]

            def run(extra=()):
                result = subprocess.run([*command, *extra], env=env, cwd=work, capture_output=True, text=True)
                self.assertEqual(result.returncode, 0, result.stdout + result.stderr)

            run()
            metabolism = out / "metabolism"
            with open(metabolism / "kolach_graftm_markers.tsv") as handle:
                markers = list(csv.DictReader(handle, delimiter="\t"))
            self.assertEqual([(m["gene_id"], m["marker"], m["status"]) for m in markers], [("001", "pmoA", "refined")])
            names, product = read_product(metabolism / "kolach_product_refined.tsv")
            self.assertEqual(list(product), ["001"])  # Genome named after the FASTA.
            self.assertTrue(product["001"]["CAZy-Starch_glycogen"])
            # The fixture's GH5;EC:3.2.1.4 domain is not in any DRAM2 substrate rule.
            self.assertFalse(product["001"]["CAZy-Cellulose"])
            pathways = (metabolism / "kolach_metabolic_pathways.tsv").read_text()
            self.assertIn("K109440", pathways)
            metadata = json.loads((metabolism / "kolach_specialisation_metadata.json").read_text())
            self.assertEqual(metadata["genome_id"], "001")
            self.assertEqual(metadata["graftm_bundle"], {"bundle_version": "test"})
            self.assertTrue((metabolism / "kolach_cazy_substrates.tsv").is_file())
            modules = metabolism / "kolach_kegg_modules.tsv"
            matrix = metabolism / "kolach_kegg_module_matrix.tsv"
            with modules.open(newline="") as handle:
                rows = list(csv.DictReader(handle, delimiter="\t"))
            self.assertEqual([(row["module_id"], row["called"]) for row in rows], [("M00001", "True")])
            self.assertFalse(matrix.exists())
            stamp = (metabolism / "kolach_specialisations.tsv").stat().st_mtime_ns
            run()
            self.assertEqual((metabolism / "kolach_specialisations.tsv").stat().st_mtime_ns, stamp)
            run(["-U", "-W"])
            self.assertEqual(matrix.read_text(), "genome\tM00001\tM00002\n001\tTrue\tTrue\n")

            rerun = work / "standalone"
            result = subprocess.run(
                [sys.executable, "-m", "kolach.cli", "specialise", "-a", str(out), "-o", str(rerun), "-U", "-W"],
                env=env, cwd=work, capture_output=True, text=True,
            )
            self.assertEqual(result.returncode, 0, result.stdout + result.stderr)
            for path in (modules, matrix, metabolism / "kolach_product_refined.tsv",
                         metabolism / "kolach_specialisations.tsv", metabolism / "kolach_specialisation_assessment.tsv",
                         metabolism / "kolach_metabolic_pathways.tsv", metabolism / "kolach_cazy_substrates.tsv"):
                self.assertEqual(path.read_bytes(), (rerun / path.name).read_bytes(), path.name)

            module_records["M00001"] = module_record("K00001")
            write_fixture_cache(database, module_records)
            run(["-U", "-W"])
            self.assertEqual(matrix.read_text(), "genome\tM00001\tM00002\n001\tFalse\tFalse\n")
            run(["--genome-id", "002"])  # Changed grouping regenerates the reports.
            self.assertEqual(list(read_product(metabolism / "kolach_product_refined.tsv")[1]), ["002"])
            self.assertFalse(matrix.exists())
            self.assertNotIn("M00002", modules.read_text())


class TestSpecialiseMetadata(unittest.TestCase):
    def test_specialise_joins_genome_metadata_and_records_provenance(self):
        import warnings

        with tempfile.TemporaryDirectory() as tmp:
            work = Path(tmp)
            ann = work / "kolach_annotations.tsv"
            ann.write_text(
                "gene_id\tgenome\taccepted_ko\n"
                "g1__1\tg1\tK00399\n"
                "g2__1\tg2\tK00001\n",
                encoding="utf-8",
            )
            meta_tsv = work / "metadata.tsv"
            meta_tsv.write_text(
                "genome\tcompleteness\tcontamination\ttaxonomy\n"
                "g1\t97.2\t1.1\td__Archaea\n"
                "g_extra\t88.0\t0.5\td__Bacteria\n",
                encoding="utf-8",
            )
            out = work / "out"
            with warnings.catch_warnings(record=True) as caught:
                warnings.simplefilter("always")
                paths = specialise(ann, out, genome_column="genome", metadata_path=meta_tsv)

            # Warnings for missing g2 and extra g_extra
            messages = [str(w.message) for w in caught if issubclass(w.category, UserWarning)]
            self.assertEqual(sum("missing from metadata" in message and "g2" in message for message in messages), 1)
            self.assertEqual(sum("not present in this run" in message and "g_extra" in message for message in messages), 1)
            rows = read_rows(paths["specialisations"])
            self.assertEqual(
                list(rows[0].keys()),
                ["genome", "specialisation", "nitrogen_specialisation", "sulfur_specialisation",
                 "completeness", "contamination", "taxonomy"],
            )
            by_genome = {row["genome"]: row for row in rows}
            self.assertEqual(by_genome["g1"]["completeness"], "97.2")
            self.assertEqual(by_genome["g1"]["taxonomy"], "d__Archaea")
            self.assertEqual(by_genome["g2"]["completeness"], "-")
            self.assertEqual(by_genome["g2"]["taxonomy"], "-")

            prov = json.loads(paths["metadata"].read_text(encoding="utf-8"))
            self.assertEqual(prov["genome_metadata"]["columns"], ["completeness", "contamination", "taxonomy"])
            self.assertEqual(prov["genome_metadata"]["id_column"], "genome")
            self.assertIn("genome_metadata", prov["inputs"])

    def test_specialise_rejects_metadata_column_collision(self):
        with tempfile.TemporaryDirectory() as tmp:
            work = Path(tmp)
            ann = work / "kolach_annotations.tsv"
            ann.write_text("gene_id\taccepted_ko\ng1\tK00001\n", encoding="utf-8")
            meta_tsv = work / "bad_meta.tsv"
            meta_tsv.write_text("genome\tspecialisation\nmag1\tbad\n", encoding="utf-8")
            with self.assertRaisesRegex(ValueError, "collide with reserved column"):
                specialise(ann, work / "out", genome_id="mag1", metadata_path=meta_tsv)


if __name__ == "__main__":
    unittest.main()
