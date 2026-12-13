"""KEGG map cache (kegg/maps.py) and the pathway viewer report (report/viewer.py); no network."""
import contextlib
import io
import json
import os
from pathlib import Path
import tempfile
import unittest
from unittest import mock

from kolach import cli
from kolach.kegg import maps as kegg_maps
from kolach.report import viewer as report
from kolach.run.layout import output_path
from kolach.run.manifest import RUN_MANIFEST
from kolach.metabolism import cazy as cazy_rules
from kolach.metabolism.evaluate import evaluate_pathway, load_rules
from kolach.metabolism.specialise import DETAIL_COLUMNS, specialise
from kolach.methods.graftm import MARKER_COLUMNS

KGML = """<?xml version="1.0"?>
<!DOCTYPE pathway SYSTEM "https://www.kegg.jp/kegg/xml/KGML_v0.7.2_.dtd">
<pathway name="path:ko00010" org="ko" number="00010" title="Glycolysis / Gluconeogenesis">
    <entry id="18" name="ko:K01623 ko:K01624 ko:K11645" type="ortholog" reaction="rn:R01068">
        <graphics name="K01623..." fgcolor="#000000" bgcolor="#BFBFFF" type="rectangle" x="483" y="407" width="46" height="17"/>
    </entry>
    <entry id="20" name="ko:K00844" type="ortholog" reaction="rn:R00299">
        <graphics name="K00844" type="rectangle" x="200" y="100" width="46" height="17"/>
    </entry>
    <entry id="21" name="ko:K00845" type="ortholog">
        <graphics name="K00845" type="line" coords="10,20,30,40.5"/>
    </entry>
    <entry id="30" name="cpd:C00031" type="compound">
        <graphics name="C00031" type="circle" x="100" y="100" width="8" height="8"/>
    </entry>
    <entry id="31" name="cpd:C00668" type="compound">
        <graphics name="C00668" type="circle" x="300" y="100" width="8" height="8"/>
    </entry>
    <entry id="40" name="path:ko00030" type="map">
        <graphics name="Pentose phosphate pathway" type="roundrectangle" x="600" y="300" width="80" height="34"/>
    </entry>
    <entry id="41" name="path:ko00010" type="map">
        <graphics name="TITLE:Glycolysis / Gluconeogenesis" type="roundrectangle" x="150" y="50" width="200" height="25"/>
    </entry>
    <entry id="50" name="undefined" type="group">
        <graphics type="rectangle" x="483" y="415" width="46" height="34"/>
        <component id="18"/>
        <component id="20"/>
    </entry>
    <relation entry1="18" entry2="20" type="ECrel">
        <subtype name="compound" value="30"/>
    </relation>
    <relation entry1="20" entry2="40" type="maplink">
        <subtype name="compound" value="31"/>
    </relation>
    <reaction id="20" name="rn:R00299" type="irreversible">
        <substrate id="30" name="cpd:C00031"/>
        <product id="31" name="cpd:C00668"/>
    </reaction>
</pathway>
"""

HIERARCHY = {"name": "ko00001", "children": [
    {"name": "09100 Metabolism", "children": [
        {"name": "09101 Carbohydrate metabolism", "children": [
            {"name": "00010 Glycolysis / Gluconeogenesis [PATH:ko00010]", "children": [
                {"name": "K00844  HK; hexokinase [EC:2.7.1.1]"},
                {"name": "K00845  glk; glucokinase [EC:2.7.1.2]"},
                {"name": "K01623  ALDO; fructose-bisphosphate aldolase, class I [EC:4.1.2.13]"},
                {"name": "K01624  FBA, fbaA; fructose-bisphosphate aldolase, class II [EC:4.1.2.13]"},
                {"name": "K11645  fbaB; fructose-bisphosphate aldolase, class I [EC:4.1.2.13]"},
            ]},
            {"name": "00030 Pentose phosphate pathway [PATH:ko00030]", "children": [
                {"name": "K00036  G6PD, zwf; glucose-6-phosphate 1-dehydrogenase [EC:1.1.1.49 1.1.1.363]"},
            ]},
        ]},
    ]},
    {"name": "09180 Brite Hierarchies", "children": [
        {"name": "09181 Protein families: metabolism", "children": [
            {"name": "01000 Enzymes [BR:ko01000]", "children": [{"name": "K99999  XYZ; no map"}]},
        ]},
    ]},
]}

KGML_PPP = """<?xml version="1.0"?>
<pathway name="path:ko00030" org="ko" number="00030" title="Pentose phosphate pathway">
    <entry id="5" name="ko:K00036" type="ortholog">
        <graphics name="K00036" type="rectangle" x="50" y="60" width="46" height="17"/>
    </entry>
</pathway>
"""

ANNOTATION_HEADER = ["gene_id", "accepted_ko", "alternative_kos", "definition", "consensus_level", "evidence"]
EVIDENCE_HEADER = ["gene_id", "ko", "method", "bit_score", "e_value", "domain_bit_score", "domain_e_value",
                   "score_type", "bit_score_threshold", "e_value_threshold", "deepkoala_probability",
                   "deepkoala_threshold", "eggnog_shared_seed_hit", "original_status", "cross_method_status",
                   "consensus_level", "supporting_methods"]


def write_tsv(path, header, rows):
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text("\n".join("\t".join(map(str, row)) for row in [header, *rows]) + "\n")


def read_payload(path):
    html = path.read_text(encoding="utf-8")
    return json.loads(html.split('<script id="kolach-data" type="application/json">', 1)[1].split("</script>", 1)[0])


class FixtureMixin:
    def setUp(self):
        self.tmp = tempfile.TemporaryDirectory()
        self.dir = Path(self.tmp.name)
        self.db = self.dir / "db"
        self.db.mkdir()
        (self.db / "ko00001.json").write_text(json.dumps(HIERARCHY))
        self.cache = kegg_maps.build_maps_cache(
            {"ko00010": KGML, "ko00030": KGML_PPP}, self.db / "ko00001.json",
            map_modules={"ko00010": ["M00001"]}, compound_names={"cpd:C00031": "D-Glucose", "cpd:C99999": "unused"},
            missing=["ko04900"], source="test",
            module_diagrams={"M00001": {"orthology": [["K00844", "hexokinase [RN:R01786]"]],
                                        "reactions": [[["R01786"], ["C00267"], ["C00668"]]],
                                        "compounds": {"C00267": "alpha-D-Glucose"}}})
        kegg_maps.write_maps_cache(self.cache, self.db / kegg_maps.MAPS_CACHE)
        (self.db / "kegg_modules.json").write_text(json.dumps({"modules": {"M00001": {
            "name": "Glycolysis", "class": "Pathway modules; Carbohydrate metabolism", "definition": "K00844 K01623"},
            "M00099": {"name": "Off-map module", "class": "Pathway modules", "definition": "K99999"}}}))
        self.run_dir = self.dir / "run"
        self.run_dir.mkdir()

    def tearDown(self):
        self.tmp.cleanup()

    def write_run(self, annotations, evidence=(), modules=None, genomes=None):
        """`genomes` ({gene: genome}) embeds a genome column, as a multi-genome run does."""
        header, rows = ANNOTATION_HEADER, annotations
        if genomes is not None:
            header = [ANNOTATION_HEADER[0], "genome", *ANNOTATION_HEADER[1:]]
            rows = [[row[0], genomes[row[0]], *row[1:]] for row in annotations]
        write_tsv(output_path(self.run_dir, "kolach_annotations.tsv"), header, rows)
        write_tsv(output_path(self.run_dir, "kolach_evidence.tsv"), EVIDENCE_HEADER, evidence)
        if modules is not None:
            header = ["genome", "module_id", "module_name", "module_class", "is_signature", *report.MODULE_FIELDS]
            write_tsv(output_path(self.run_dir, "kolach_kegg_modules.tsv"), header, modules)


def evidence_row(gene, ko, method, status, bit="-", prob="-"):
    return [gene, ko, method, bit, "1e-30" if bit != "-" else "-", "-", "-", "full" if bit != "-" else "probability",
            "100.0" if bit != "-" else "-", "-", prob, "0.9" if prob != "-" else "-", "False", status, status,
            "single_tool", method]


class TestKgml(FixtureMixin, unittest.TestCase):
    def test_parse_kgml_keeps_entries_graphics_and_reactions(self):
        record = kegg_maps.parse_kgml(KGML)
        self.assertEqual((record["number"], record["title"]), ("00010", "Glycolysis / Gluconeogenesis"))
        entries = {entry["id"]: entry for entry in record["entries"]}
        self.assertEqual(entries[18]["kos"], ["K01623", "K01624", "K11645"])
        self.assertEqual(entries[18]["graphics"][0]["x"], 483)
        self.assertEqual(entries[21]["graphics"][0]["coords"], [10, 20, 30, 40.5])
        self.assertNotIn("kos", entries[30])
        self.assertEqual(entries[50]["components"], [18, 20])
        self.assertEqual(record["reactions"], [{"entry": 20, "name": "rn:R00299", "reversible": False,
                                                "substrates": [30], "products": [31]}])
        self.assertEqual(record["relations"], [[18, 20, "ECrel", [["compound", "30"]]],
                                               [20, 40, "maplink", [["compound", "31"]]]])
        with self.assertRaises(ValueError):
            kegg_maps.parse_kgml("<notpathway/>")

    def test_hierarchy_maps_and_kos(self):
        maps = kegg_maps.hierarchy_maps(self.db / "ko00001.json")
        self.assertEqual(list(maps), ["ko00010", "ko00030"])
        self.assertEqual(maps["ko00010"], {"name": "Glycolysis / Gluconeogenesis", "category": "09100 Metabolism",
                                           "subcategory": "09101 Carbohydrate metabolism"})
        kos = kegg_maps.hierarchy_kos(self.db / "ko00001.json")
        self.assertEqual(kos["K00844"], {"symbol": "HK", "name": "hexokinase", "ec": "2.7.1.1"})
        self.assertEqual(kos["K00036"]["ec"], "1.1.1.49 1.1.1.363")
        self.assertEqual(kos["K99999"], {"symbol": "XYZ", "name": "no map", "ec": ""})

    def test_rest_listings(self):
        self.assertEqual(kegg_maps.parse_module_links("md:M00002\tpath:map00010\nmd:M00001\tpath:map00010\n"
                                                      "md:M00001\tpath:map01100\n"),
                         {"ko00010": ["M00001", "M00002"], "ko01100": ["M00001"]})
        self.assertEqual(kegg_maps.parse_map_listing("ko01100\tMetabolic pathways\n\nko00010\tGlycolysis\n"),
                         {"ko01100": "Metabolic pathways", "ko00010": "Glycolysis"})
        self.assertEqual(kegg_maps.parse_name_listing("cpd:C00001\tH2O; Water\nC00002\tATP\n", "cpd"),
                         {"cpd:C00001": "H2O", "cpd:C00002": "ATP"})
        with self.assertRaises(ValueError):
            kegg_maps.parse_module_links("M00001 map00010\n")
        with self.assertRaises(ValueError):
            kegg_maps.parse_map_listing("M00002\tNew module\n")

    def test_module_flat_files(self):
        text = ("ENTRY       M00001            Pathway   Module\n"
                "NAME        Glycolysis\n"
                "DEFINITION  (K00844,K00845) K01623\n"
                "ORTHOLOGY   K00844,K00845  hexokinase/glucokinase [EC:2.7.1.1 2.7.1.2] [RN:R01786]\n"
                "            K01623  aldolase [EC:4.1.2.13] [RN:R01068]\n"
                "            K00239,K00240 succinate dehydrogenase [RN:R02164]\n"
                "CLASS       Pathway modules\n"
                "REACTION    R01786  C00267 -> C00668\n"
                "            R01068,R01070  C00354 <=> C00111 + C00118\n"
                "            R02017 C00008 -> C00206\n"
                "COMPOUND    C00267  alpha-D-Glucose\n"
                "            C00668  alpha-D-Glucose 6-phosphate\n"
                "///\n")
        module = kegg_maps.parse_module_flat_files(text)["M00001"]
        self.assertEqual(module["orthology"][1], ["K01623", "aldolase [EC:4.1.2.13] [RN:R01068]"])
        self.assertEqual(module["reactions"], [[["R01786"], ["C00267"], ["C00668"]],
                                               [["R01068", "R01070"], ["C00354"], ["C00111", "C00118"]],
                                               [["R02017"], ["C00008"], ["C00206"]]])
        # KEGG sometimes separates the identifiers with a single space.
        self.assertEqual(module["orthology"][2], ["K00239,K00240", "succinate dehydrogenase [RN:R02164]"])
        self.assertEqual(module["compounds"]["C00668"], "alpha-D-Glucose 6-phosphate")

    def test_cache_round_trip_and_map_kinds(self):
        loaded = kegg_maps.load_kegg_maps(self.db / kegg_maps.MAPS_CACHE)
        self.assertEqual(loaded["maps"]["ko00010"]["modules"], ["M00001"])
        self.assertEqual(loaded["maps"]["ko00010"]["kind"], "standard")
        self.assertEqual(loaded["missing"], ["ko04900"])
        # Only compounds the maps use are kept.
        self.assertEqual(loaded["compounds"], {"cpd:C00031": "D-Glucose"})
        overview = kegg_maps.build_maps_cache({"ko01200": KGML_PPP.replace("00030", "01200")},
                                              self.db / "ko00001.json", map_names={"ko01200": "Carbon metabolism"})
        record = overview["maps"]["ko01200"]
        self.assertEqual((record["name"], record["kind"], record["subcategory"]),
                         ("Carbon metabolism", "overview", "09101 Global and overview maps"))
        self.assertEqual(kegg_maps.map_kind("ko01100"), "global")
        bad = self.dir / "bad.json"
        bad.write_text(json.dumps({"version": 1, "maps": {"ko00010": {"entries": []}}}))
        with self.assertRaisesRegex(ValueError, "refresh-kegg"):
            kegg_maps.load_kegg_maps(bad)
        for payload in ("not json", json.dumps({"version": 99, "maps": {"ko00010": {"entries": []}}}),
                        json.dumps({"version": 2, "maps": {}}), json.dumps({"version": 2, "maps": {"x": {}}})):
            bad.write_text(payload)
            self.assertFalse(kegg_maps.is_valid_maps_json(bad), payload)
        with self.assertRaises(ValueError):
            kegg_maps.build_maps_cache({"ko00010": "<pathway><entry id='x'/></pathway>"}, self.db / "ko00001.json")

    def test_download_reads_local_kgml_and_rest_listings(self):
        kgml_dir = self.dir / "kgml"
        kgml_dir.mkdir()
        (kgml_dir / "ko00010.xml").write_text(KGML)
        # A map only the local snapshot has is still cached.
        (kgml_dir / "ko01200.xml").write_text(KGML_PPP.replace("00030", "01200"))
        responses = {"list/pathway/ko": "ko00010\tGlycolysis\nko01200\tCarbon metabolism\n",
                     "link/pathway/module": "md:M00001\tpath:map00010\n",
                     "list/compound": "C00031\tD-Glucose; Grape sugar\n", "list/glycan": "", "list/drug": "",
                     "list/module": "md:M00001\tGlycolysis\nmd:M00002\tCore\n",
                     "get/M00001+M00002": "ENTRY       M00001\nREACTION    R01786  C00267 -> C00668\n///\n"
                                          "ENTRY       M00002\n///\n"}
        with mock.patch("kolach.metabolism.modules._fetch", side_effect=responses.__getitem__), \
                mock.patch("kolach.metabolism.modules.KEGG_RATE_LIMIT_SECONDS", 0), \
                contextlib.redirect_stdout(io.StringIO()):
            path = kegg_maps.download_kegg_maps(self.db, kgml_dir=kgml_dir)
        cache = kegg_maps.load_kegg_maps(path)
        self.assertEqual(sorted(cache["maps"]), ["ko00010", "ko01200"])
        self.assertEqual(cache["missing"], ["ko00030"])
        self.assertEqual(cache["maps"]["ko01200"]["name"], "Carbon metabolism")
        self.assertEqual(cache["compounds"]["cpd:C00031"], "D-Glucose")
        self.assertEqual(sorted(cache["module_diagrams"]), ["M00001", "M00002"])
        self.assertEqual(cache["module_diagrams"]["M00001"]["reactions"], [[["R01786"], ["C00267"], ["C00668"]]])

    def test_download_skips_kgml_that_kegg_lacks(self):
        from urllib.error import HTTPError

        def fetch(endpoint):
            if endpoint == "get/ko00010/kgml":
                return KGML
            if endpoint == "get/ko00030/kgml":
                raise HTTPError(endpoint, 404, "Not Found", None, None)
            return {"list/pathway/ko": "ko00010\tGlycolysis\nko00030\tPPP\n",
                    "list/module": "md:M00001\tGlycolysis\n"}.get(endpoint, "")

        with mock.patch("kolach.metabolism.modules._fetch", side_effect=fetch), \
                mock.patch("kolach.metabolism.modules.KEGG_RATE_LIMIT_SECONDS", 0), \
                contextlib.redirect_stdout(io.StringIO()):
            cache = kegg_maps.load_kegg_maps(kegg_maps.download_kegg_maps(self.db, force_download=True))
        self.assertEqual((list(cache["maps"]), cache["missing"]), (["ko00010"], ["ko00030"]))


class TestReport(FixtureMixin, unittest.TestCase):
    def data(self, **options):
        return report.collect_report_data(self.run_dir, self.db / kegg_maps.MAPS_CACHE,
                                          hierarchy_json=self.db / "ko00001.json",
                                          modules_cache=self.db / "kegg_modules.json", **options)

    def test_entry_status_takes_the_best_ko(self):
        accepted, alternative = {"K1"}, {"K2"}
        self.assertEqual(report.entry_status(["K3", "K1", "K2"], accepted, alternative), "accepted")
        self.assertEqual(report.entry_status(["K3", "K2"], accepted, alternative), "alternative")
        self.assertEqual(report.entry_status(["K3"], accepted, alternative), "absent")
        self.assertEqual(report.entry_status([], accepted, alternative), "absent")

    def test_single_genome_calls_stats_evidence_and_modules(self):
        self.write_run(
            [["g1", "K00844", "-", "hexokinase", "unanimous", "kofam,eggnog"],
             ["g2", "-", "K01624,K00036", "-", "conflict", "deepkoala"],
             ["g3", "K00036", "K00844", "G6PD", "majority", "kofam"],
             ["g4", "-", "-", "-", "unannotated", "-"]],
            [evidence_row("g1", "K00844", "kofam", "threshold_passing", bit="300.0"),
             evidence_row("g2", "K01624", "deepkoala", "below_threshold", prob="0.5"),
             evidence_row("g4", "K00845", "kofam", "below_threshold", bit="20.0"),
             evidence_row("g4", "K99999", "kofam", "below_threshold", bit="20.0")],
            [["bin", "M00001", "Glycolysis", "Pathway modules", "False", "False", "0.5", "0.5", "0.5", "2",
              "K00844", "K01623"]])
        data = self.data()
        self.assertEqual(data["genomes"], ["bin"])
        calls = data["calls"]["bin"]
        # An accepted KO is never also alternative; K00845 and K99999 (a module KO) have only failed evidence.
        self.assertEqual((calls["a"], calls["x"], calls["w"]), (["K00036", "K00844"], ["K01624"], ["K00845", "K99999"]))
        maps = {item["id"]: item for item in data["maps"]}
        # Entries: 18 (K01623/K01624/K11645 -> alternative), 20 (K00844 accepted), 21 (K00845 absent).
        self.assertEqual(maps["ko00010"]["stats"]["bin"], [1, 1, 3])
        self.assertEqual(maps["ko00030"]["stats"]["bin"], [1, 0, 1])
        self.assertIn("nodes", maps["ko00010"])
        nodes = {node["i"]: node for node in maps["ko00010"]["nodes"]}
        # Labels: EC on metabolic maps, compound names, map links resolved to map ids.
        self.assertEqual(nodes[20]["l"], "2.7.1.1")
        self.assertEqual((nodes[30]["l"], nodes[30]["r"]), ("D-Glucose", "cpd:C00031"))
        self.assertEqual((nodes[31]["l"], nodes[40]["r"]), ("C00668", "ko00030"))
        self.assertEqual(nodes[21]["c"], [10, 20, 30, 40.5])
        self.assertEqual(maps["ko00010"]["edges"], [[30, 20, 31, 0]])
        self.assertEqual(maps["ko00010"]["bounds"], [10, 20, 640, 432])
        genes = {gene["id"]: gene for gene in data["genes"]}
        # g4's KOs are weak evidence; K99999 is on no map but in module M00099, so it is kept too.
        self.assertEqual(sorted(genes), ["g1", "g2", "g3", "g4"])
        self.assertEqual([row[0] for row in genes["g4"]["e"]], ["K00845", "K99999"])
        self.assertEqual(genes["g1"]["e"][0][:4], ["K00844", "kofam", "300.0", "1e-30"])
        self.assertIsNone(genes["g1"]["e"][0][report.EVIDENCE_FIELDS.index("deepkoala_probability")])
        self.assertEqual(data["ko_genes"]["K00844"], [0, 2])
        self.assertEqual(data["modules"]["M00001"]["def"], "K00844 K01623")
        # Every module is listed, with its maps and diagram data, also modules on no embedded map.
        self.assertEqual(data["modules"]["M00001"]["maps"], ["ko00010"])
        self.assertEqual(data["modules"]["M00001"]["rx"], [[["R01786"], ["C00267"], ["C00668"]]])
        self.assertEqual(data["modules"]["M00099"]["maps"], [])
        self.assertEqual(data["kos"]["K99999"], ["XYZ", "no map", ""])
        # Relations are only drawn on maps without reactions, and never maplink/ECrel ones.
        self.assertEqual(maps["ko00010"]["rel"], [])
        self.assertEqual(nodes[50]["cm"], [18, 20])
        self.assertEqual(data["module_calls"]["bin"]["M00001"][0], "False")
        self.assertEqual(data["kos"]["K00844"], ["HK", "hexokinase", "2.7.1.1"])
        self.assertTrue(data["meta"]["has_modules"])

    def test_organized_run_uses_embedded_genomes_and_default_gffs(self):
        write_tsv(output_path(self.run_dir, "kolach_annotations.tsv"),
                  ["gene_id", "genome", "source_gene_id", *ANNOTATION_HEADER[1:]],
                  [["a__c1_1", "a", "c1_1", "K00844", "-", "hexokinase", "single_tool", "kofam"],
                   ["b__c1_1", "b", "c1_1", "K00844", "-", "hexokinase", "single_tool", "kofam"]])
        write_tsv(output_path(self.run_dir, "kolach_evidence.tsv"), EVIDENCE_HEADER, [])
        (self.run_dir / "kolach_run.json").write_text(json.dumps({
            "inputs": [{"genome": "a"}, {"genome": "b"}],
        }))
        for name in ("a", "b"):
            gff = output_path(self.run_dir, "prodigal_genes.gff", genome=name)
            gff.parent.mkdir(parents=True, exist_ok=True)
            gff.write_text(
                '##sequence-region c1 1 100\nc1\tProdigal\tCDS\t1\t20\t.\t+\t0\tID=1_1\n')
        data = self.data(layout=True)
        self.assertEqual(data["genomes"], ["a", "b"])
        self.assertEqual(set(data["layout"]), {"a", "b"})

    def test_invalid_module_ids_are_rejected(self):
        self.write_run([["g1", "K00844", "-", "-", "unanimous", "kofam"]],
                       modules=[["bin", "M9'\"><img>", "x", "y", "False", "False", "0", "0", "0", "1", "", ""]])
        with self.assertRaisesRegex(ValueError, "invalid module_id"):
            self.data()

    def test_maps_without_calls_are_listed_but_not_embedded(self):
        self.write_run([["g1", "K00036", "-", "-", "unanimous", "kofam"]])
        maps = {item["id"]: item for item in self.data()["maps"]}
        self.assertNotIn("nodes", maps["ko00010"])
        self.assertEqual(maps["ko00010"]["stats"], {"run": [0, 0, 3]})
        self.assertIn("nodes", maps["ko00030"])

    def test_genome_names_and_maps(self):
        self.write_run([["a__g1", "K00844", "-", "-", "unanimous", "kofam"],
                        ["b__g1", "-", "K00844", "-", "conflict", "kofam"]])
        # No map: one genome named after the directory, or as given.
        self.assertEqual(self.data()["genomes"], ["run"])
        self.assertEqual(self.data(genome_id="mag1")["genomes"], ["mag1"])
        (self.run_dir / "kolach_run.json").write_text(json.dumps({"inputs": [{"genome": "from_manifest"}]}))
        self.assertEqual(self.data()["genomes"], ["from_manifest"])
        # A multi-genome run's embedded genome column splits the genes.
        write_tsv(output_path(self.run_dir, "kolach_annotations.tsv"),
                  ["gene_id", "genome", "source_gene_id", *ANNOTATION_HEADER[1:]],
                  [["a__g1", "a", "g1", "K00844", "-", "-", "unanimous", "kofam"],
                   ["b__g1", "b", "g1", "-", "K00844", "-", "conflict", "kofam"]])
        data = self.data()
        self.assertEqual(data["genomes"], ["a", "b"])
        self.assertEqual((data["calls"]["a"]["a"], data["calls"]["b"]["x"]), (["K00844"], ["K00844"]))
        maps = {item["id"]: item for item in data["maps"]}
        self.assertEqual(maps["ko00010"]["stats"], {"a": [1, 0, 3], "b": [0, 1, 3]})
        self.assertEqual(self.data(genomes=["b"])["genomes"], ["b"])
        with self.assertRaisesRegex(ValueError, "unknown genome"):
            self.data(genomes=["c"])

    def test_explicit_genome_beats_stale_files_of_an_earlier_run(self):
        # A reused output directory can hold a module table from an earlier run.
        self.write_run([["g1", "K00844", "-", "-", "unanimous", "kofam"]],
                       modules=[["old", "M00001", "Glycolysis", "Pathway modules", "False", "True", "1", "1", "1",
                                 "2", "K00844", ""]])
        data = self.data(genome_id="solo", specialisation=False)
        self.assertEqual(data["genomes"], ["solo"])
        self.assertEqual((data["module_calls"], data["meta"]["has_modules"]), ({"solo": {}}, False))

    def test_tables_of_other_genome_groupings_are_not_reused(self):
        # Specialised by the embedded genome column, then viewed as one renamed genome: the
        # run's tables describe other genomes, so calls are recomputed from accepted KOs.
        self.write_run([["g1", "K00362", "-", "-", "single_tool", "kofam"],
                        ["g2", "K01601", "-", "-", "single_tool", "kofam"]], genomes={"g1": "a", "g2": "b"})
        specialise(output_path(self.run_dir, "kolach_annotations.tsv"), self.run_dir,
                   genome_column="genome", organized=True)
        self.assertEqual(self.data()["pathways"]["source"], "run")
        self.assertEqual(self.data(genome_id="x")["pathways"]["source"], "accepted")
        # Specialised as one named genome, viewed under another name.
        self.write_run([["g1", "K00362", "-", "-", "single_tool", "kofam"]])
        specialise(output_path(self.run_dir, "kolach_annotations.tsv"), self.run_dir,
                   genome_id="a", organized=True)
        self.assertEqual(self.data(genome_id="a")["pathways"]["source"], "run")
        self.assertEqual(self.data(genome_id="b")["pathways"]["source"], "accepted")

    def test_tables_grouped_by_a_recorded_gene_genome_map_are_not_reused(self):
        # Gene-genome maps are no longer supported: specialisation tables an older
        # run grouped with one are recomputed from accepted KOs, not shown as is.
        self.write_run([["g1", "K00360", "-", "-", "single_tool", "kofam"]])
        annotations = output_path(self.run_dir, "kolach_annotations.tsv")
        specialise(annotations, self.run_dir, genome_id="a", organized=True)
        metadata = output_path(self.run_dir, report.SPECIALISATION_METADATA)
        recorded = json.loads(metadata.read_text())
        recorded["genome_id"] = None
        recorded["inputs"]["genome_map"] = {"path": str(self.dir / "old-map.tsv")}
        metadata.write_text(json.dumps(recorded))
        data = self.data(genome_id="a")
        self.assertEqual(data["pathways"]["source"], "accepted")

    def test_report_reuses_genome_id_recorded_in_settings(self):
        self.write_run([["g1", "K00844", "-", "-", "single_tool", "kofam"]])
        (self.run_dir / RUN_MANIFEST).write_text(json.dumps(
            {"inputs": [{"genome": "source"}], "settings": {"add_report": True, "genome_id": "named"}}))
        self.assertEqual(self.data()["genomes"], ["named"])

    def test_render_embeds_inert_json(self):
        definition = "<!-- <script></script> text"
        self.write_run([["g1", "K00844", "-", definition, "unanimous", "kofam"]])
        output = report.build_report(self.run_dir, self.db, genome_id="__proto__")
        self.assertEqual(output, self.run_dir / "visualizations" / report.REPORT_FILE)
        html = output.read_text()
        self.assertNotIn(report.DATA_PLACEHOLDER, html)
        # Only the layout library, data block, and viewer script close a script element.
        self.assertEqual(html.count("</script>"), 3)
        self.assertIn("dagre", html.split("const DATA = ", 1)[0])
        data = read_payload(output)
        self.assertEqual(data["genes"][0]["d"], definition)
        self.assertEqual(data["calls"]["__proto__"]["a"], ["K00844"])
        with self.assertRaisesRegex(FileNotFoundError, "refresh-kegg"):
            report.build_report(self.run_dir, self.dir / "empty_db")
        with self.assertRaisesRegex(FileNotFoundError, "kolach annotate"):
            report.build_report(self.dir, self.db)


class TestSpecialisationPathways(FixtureMixin, unittest.TestCase):
    def data(self, **options):
        return report.collect_report_data(self.run_dir, self.db / kegg_maps.MAPS_CACHE,
                                          hierarchy_json=self.db / "ko00001.json", **options)

    def write_markers(self, path, gene):
        write_tsv(path, MARKER_COLUMNS, [[gene, "narG_nxrA", "K00370", "accepted", "Root; NarG", "narG",
                                          "K003700", "refined", ""]])

    def test_standalone_report_uses_current_specialisation_only(self):
        annotations = output_path(self.run_dir, "kolach_annotations.tsv")
        self.write_run([["g1", "K00362", "-", "-", "single_tool", "kofam"]])
        specialise(annotations, self.run_dir, genome_id="bin", organized=True)
        self.write_run([["g1", "K01601", "-", "-", "single_tool", "kofam"]])
        manifest = self.run_dir / RUN_MANIFEST
        manifest.write_text(json.dumps({"inputs": [{"genome": "bin"}], "settings": {"add_specialisations": False}}))
        os.utime(manifest, (1, 1))
        data = self.data()["pathways"]
        self.assertEqual(data["source"], "accepted")
        self.assertEqual(data["calls"]["bin"]["Calvin_Benson-all"]["f"], ["K01601"])
        self.assertEqual(data["calls"]["bin"]["nitrogen_redox-nitrate_reduction"]["f"], [])
        # A standalone specialisation performed after annotate is valid when it used these annotations.
        specialise(annotations, self.run_dir, genome_id="bin", organized=True)
        # Fresh specialisation without a module cache must not revive old modules.
        old = output_path(self.run_dir, "kolach_kegg_modules.tsv")
        old.write_text("module_id\tgenome\nM00001\tbin\n")
        os.utime(old, (0, 0))
        payload = self.data()
        self.assertEqual(payload["module_calls"], {"bin": {}})
        data = payload["pathways"]
        self.assertEqual(data["source"], "run")
        self.assertEqual(data["calls"]["bin"]["Calvin_Benson-all"]["f"], ["K01601"])

    def test_report_ignores_truncated_optional_metadata(self):
        self.write_run([["g1", "K01601", "-", "-", "single_tool", "kofam"]])
        metadata = output_path(self.run_dir, report.SPECIALISATION_METADATA)
        metadata.parent.mkdir(exist_ok=True)
        metadata.write_text('{"inputs":')
        manifest = self.run_dir / RUN_MANIFEST
        manifest.write_text(json.dumps({"inputs": [{"genome": "bin"}], "settings": {"add_specialisations": False}}))
        for time in (1, 3):
            os.utime(metadata, (time, time))
            os.utime(manifest, (2, 2))
            self.assertEqual(self.data()["pathways"]["source"], "accepted")

    def test_report_rescores_specialisations_after_membership_changes(self):
        rows = [["g1", "K00362", "-", "-", "single_tool", "kofam"],
                ["g2", "K01601", "-", "-", "single_tool", "kofam"]]
        self.write_run(rows, genomes={"g1": "a", "g2": "b"})
        specialise(output_path(self.run_dir, "kolach_annotations.tsv"), self.run_dir,
                   genome_column="genome", organized=True)
        self.assertEqual(self.data()["pathways"]["source"], "run")
        # The genes now belong to the other genomes: the run's tables no longer match.
        self.write_run(rows, genomes={"g1": "b", "g2": "a"})
        data = self.data()["pathways"]
        self.assertEqual(data["source"], "accepted")
        self.assertEqual(data["calls"]["a"]["Calvin_Benson-all"]["f"], ["K01601"])
        self.assertEqual(data["calls"]["a"]["nitrogen_redox-nitrate_reduction"]["f"], [])

    def test_run_calls_are_rescored_from_their_features(self):
        self.write_run([["g1", "K00370", "-", "-", "unanimous", "kofam"],
                        ["g2", "K00362", "-", "-", "unanimous", "kofam"],
                        ["g3", "K00363", "-", "-", "unanimous", "kofam"],
                        ["g4", "K01601", "K00927", "-", "unanimous", "kofam"]])
        markers = output_path(self.run_dir, "kolach_graftm_markers.tsv")
        self.write_markers(markers, "g1")
        specialise(output_path(self.run_dir, "kolach_annotations.tsv"), self.run_dir, genome_id="bin",
                   markers=markers, organized=True)
        sp = self.data()["pathways"]
        self.assertEqual((sp["source"], list(sp["calls"])), ("run", ["bin"]))
        rules = {rule.pathway_id: rule for rule in load_rules()}
        self.assertEqual(sp["order"], list(rules))
        calls = sp["calls"]["bin"]
        self.assertEqual(len(calls), len(rules))
        # Every call of the current rules is reproduced from the features the row reports.
        self.assertTrue(all(call["ok"] for call in calls.values()))
        nitrate = calls["nitrogen_redox-nitrate_reduction"]
        # GraftM replaced the ambiguous K00370 by narG (K003700).
        self.assertEqual(nitrate["f"], ["K00362", "K00363", "K003700"])
        self.assertEqual(len(nitrate["rs"]), len(rules["nitrogen_redox-nitrate_reduction"].routes))
        self.assertEqual(sp["rules"]["nitrogen_redox-nitrate_reduction"]["rt"], [["1", "2"], ["1", "3", "15"]])
        self.assertEqual(sp["rules"]["Calvin_Benson-all"]["sig"], "K01601,K01602")
        self.assertTrue(calls["Calvin_Benson-all"]["sg"])
        self.assertEqual(sp["gm"], [["g1", 0, "narG_nxrA", "K00370", "accepted", "Root; NarG", "narG", "K003700",
                                     "refined", ""]])
        self.assertEqual(sp["markers"]["K003700"], "narG")
        self.assertEqual(set(sp["labels"]["bin"]), set(report.LABEL_FIELDS))
        # A call that the rules no longer reproduce is flagged, and the table's values are kept.
        table = output_path(self.run_dir, report.PATHWAYS_TABLE)
        lines = table.read_text().splitlines()
        row = next(i for i, line in enumerate(lines) if "\tnitrogen_redox-nitrate_reduction\t" in line)
        cells = lines[row].split("\t")
        cells[4] = "0.25"
        lines[row] = "\t".join(cells)
        table.write_text("\n".join(lines) + "\n")
        stale = self.data()["pathways"]["calls"]["bin"]["nitrogen_redox-nitrate_reduction"]
        self.assertEqual((stale["ok"], stale["kc"]), (False, 0.25))
        # Without the specialisation outputs, pathways are scored from accepted KOs (no refinements).
        plain = self.data(specialisation=False, genome_id="bin")["pathways"]
        self.assertEqual((plain["source"], plain["gm"], plain["labels"]), ("accepted", [], {}))
        accepted = {"K00370", "K00362", "K00363", "K01601"}
        for pathway_id, rule in rules.items():
            expected = evaluate_pathway(rule, accepted)
            call = plain["calls"]["bin"][pathway_id]
            self.assertEqual((call["c"], call["kc"], call["rt"]),
                             (expected["called"], expected["ko_coverage"], expected["ko_coverage_route"]))
        self.assertNotIn("K003700", plain["calls"]["bin"]["nitrogen_redox-nitrate_reduction"]["f"])

    def test_multi_genome_markers_and_rule_kos(self):
        write_tsv(output_path(self.run_dir, "kolach_annotations.tsv"),
                  ["gene_id", "genome", "source_gene_id", *ANNOTATION_HEADER[1:]],
                  [["a__g1", "a", "g1", "K00370", "-", "-", "unanimous", "kofam"],
                   ["b__g1", "b", "g1", "K01601", "-", "-", "unanimous", "kofam"]])
        write_tsv(output_path(self.run_dir, "kolach_evidence.tsv"), EVIDENCE_HEADER, [])
        rule = next(rule for rule in load_rules() if rule.pathway_id == "nitrogen_redox-nitrate_reduction")
        result = {"genome": "a", "assessment": "not_detected", **evaluate_pathway(rule, {"K003700"})}
        write_tsv(output_path(self.run_dir, report.PATHWAYS_TABLE), DETAIL_COLUMNS,
                  [[str(result.get(name, "")) for name in DETAIL_COLUMNS],
                   ["c", "nitrogen_redox-nitrate_reduction", "True", "1", "1", "True", "1+2", "", "", "", "", ""],
                   ["a", "retired_pathway-all", "True", "1", "1", "True", "1", "", "", "", "", ""]])
        self.write_markers(output_path(self.run_dir, "kolach_graftm_markers.tsv"), "a__g1")
        data = self.data()
        sp = data["pathways"]
        # Rows of genomes outside the report and of pathways the rules lack are left out.
        self.assertEqual(list(sp["calls"]["a"]), ["nitrogen_redox-nitrate_reduction"])
        self.assertEqual((sp["calls"]["b"], sp["skipped"]), ({}, 1))
        self.assertTrue(sp["calls"]["a"]["nitrogen_redox-nitrate_reduction"]["ok"])
        self.assertEqual(sp["gm"][0][:2], ["a__g1", 0])
        # Rule KOs get gene cards even when no map shows them.
        self.assertIn("K00370", data["ko_genes"])
        self.assertIn("K01601", data["ko_genes"])


    def test_bad_table_values_and_unmatched_genomes(self):
        self.write_run([["g1", "K00362", "-", "-", "unanimous", "kofam"]])
        write_tsv(output_path(self.run_dir, report.PATHWAYS_TABLE), DETAIL_COLUMNS,
                  [["solo", "nitrogen_redox-nitrate_reduction", "False", "NA", "-", "True", "1+2", "K00362",
                    "K00363;<img src=x onerror=alert(1)>", "", "", "not_detected"]])
        call = self.data(genome_id="solo")["pathways"]["calls"]["solo"]["nitrogen_redox-nitrate_reduction"]
        # Unreadable coverages count as 0 and only KO or marker IDs are kept from the table.
        self.assertEqual((call["rc"], call["kc"], call["m"]), (0.0, 0.0, ["K00363"]))
        self.assertFalse(call["ok"])
        # A table naming none of the report's genomes is not silently empty: score from accepted KOs, say so.
        sp = self.data(genome_id="renamed")["pathways"]
        self.assertEqual((sp["source"], sp["unmatched"], len(sp["calls"]["renamed"])), ("accepted", ["solo"], 55))


class TestCazy(FixtureMixin, unittest.TestCase):
    def data(self, **options):
        return report.collect_report_data(self.run_dir, self.db / kegg_maps.MAPS_CACHE, **options)

    def test_cazyme_genes_and_substrate_calls(self):
        self.write_run([["g1", "K00844", "-", "-", "unanimous", "kofam"]])
        # Without dbCAN columns there is no CAZyme section.
        self.assertIsNone(self.data()["cazy"])
        header = [*ANNOTATION_HEADER, *report.CAZY_FIELDS]
        blank = ["-"] * len(report.CAZY_FIELDS)
        write_tsv(output_path(self.run_dir, "kolach_annotations.tsv"), header, [
            ["g1", "K20542", "-", "endoglucanase", "unanimous", "kofam",
             "GH8", "GH8_e0", "cellulose", "GH8;EC:3.2.1.4", "3.2.1.4:5", "GH8", "dbCANsub;diamond;hmm", "3"],
            ["g2", "-", "-", "-", "unannotated", "-", "CBM50;GH23", "-", "-", "GH23;EC:4.2.2.n1|bad", "-", "-", "hmm", "1"],
            ["g3", "-", "-", "-", "unannotated", "-", *blank]])
        cazy = self.data(genome_id="bin")["cazy"]
        self.assertEqual([row[0] for row in cazy["genes"]], ["g1", "g2"])
        self.assertEqual(cazy["genes"][0][cazy["fields"].index("dbcan_sub_substrate")], "cellulose")
        self.assertEqual(cazy["calls"]["bin"]["CAZy-Cellulose"], [True, ["GH8;EC:3.2.1.4"], ["g1"]])
        # Each gene carries its pairs as the calls read them; a malformed value gives none.
        pairs = cazy["fields"].index("pairs")
        self.assertEqual([row[pairs] for row in cazy["genes"]], [["GH8;EC:3.2.1.4"], []])
        self.assertTrue(cazy["subs"]["CAZy-Cellulose"]["poly"])
        self.assertIn(["Cellulose", sorted(cazy_rules.load_cazy_rules()["Cellulose"])], cazy["subs"]["CAZy-Cellulose"]["rules"])
        # An unreadable family;EC value is skipped, not fatal.
        self.assertEqual(cazy["malformed"], 1)
        # Same calls as kolach's substrate caller.
        _, _, details = cazy_rules.call_substrates({"bin": {"g1": {"GH8;EC:3.2.1.4"}, "g2": set()}})
        self.assertEqual({row["substrate"]: row["called"] for row in details},
                         {name: call[0] for name, call in cazy["calls"]["bin"].items()})
        # A run's substrate table that disagrees is counted.
        write_tsv(output_path(self.run_dir, report.CAZY_TABLE), cazy_rules.DETAIL_COLUMNS,
                  [["bin", "CAZy-Cellulose", "Cellulose", "True", "False", "", "", ""]])
        self.assertEqual(self.data(genome_id="bin")["cazy"]["stale"], 1)
        self.assertEqual(self.data(genome_id="bin", specialisation=False)["cazy"]["stale"], 0)


class TestReportCli(FixtureMixin, unittest.TestCase):
    def test_report_subcommand(self):
        write_tsv(output_path(self.run_dir, "kolach_annotations.tsv"), ANNOTATION_HEADER,
                  [["g1", "K00844", "-", "-", "unanimous", "kofam"]])
        out = self.dir / "viewer.html"
        with contextlib.redirect_stderr(io.StringIO()) as stderr:
            cli.main(["report", "-a", str(self.run_dir), "-D", str(self.db), "-o", str(out), "-i", "mag1"])
        self.assertIn("Wrote pathway viewer", stderr.getvalue())
        with contextlib.redirect_stderr(io.StringIO()) as stderr:
            cli.main(["-q", "report", "-a", str(self.run_dir), "-D", str(self.db), "-o", str(out), "-i", "mag1"])
        self.assertNotIn("Wrote pathway viewer", stderr.getvalue())
        self.assertIn('"genomes":["mag1"]', out.read_text())
        with contextlib.redirect_stderr(io.StringIO()) as stderr, self.assertRaises(SystemExit) as raised:
            cli.main(["report", "-a", str(self.run_dir), "-D", str(self.dir / "nowhere")])
        self.assertEqual(raised.exception.code, 1)
        self.assertIn("kolach report: error", stderr.getvalue())

    def test_annotate_genome_id_names_the_report_genome(self):
        parser = cli.build_parser()
        args = parser.parse_args(["annotate", "-p", "x.faa", "-D", str(self.db), "-o", "out", "-d", "kofam",
                                  "-R", "-i", "Foo"])
        args.genome_fasta = None
        with mock.patch.object(cli, "expand_inputs", return_value=[Path("x.faa")]):
            config = cli.annotate_config(args)
        self.assertEqual((config["add_report"], config["genome_id"]), (True, "Foo"))

    def test_annotate_add_report_needs_a_valid_map_cache(self):
        args = cli.build_parser().parse_args(["annotate", "-p", "x.faa", "-D", str(self.db), "-o", "out",
                                              "-d", "kofam", "-R"])
        self.assertTrue(args.add_report)
        cli.check_kegg_maps_cache(self.db)
        with self.assertRaisesRegex(ValueError, "refresh-kegg"):
            cli.check_kegg_maps_cache(self.dir)
        (self.dir / kegg_maps.MAPS_CACHE).write_text("{}")
        with self.assertRaisesRegex(ValueError, "Invalid KEGG map cache"):
            cli.check_kegg_maps_cache(self.dir)


class TestReportUpgrades(FixtureMixin, unittest.TestCase):
    def test_compare_enrichment_overlay_tables_and_na_handling(self):
        self.write_run([["g1", "K00844", "-", "hexokinase", "unanimous", "kofam"]])
        self.assertIsNone(report.collect_report_data(self.run_dir, self.db / kegg_maps.MAPS_CACHE)["compare"])

        cmp_dir = self.dir / "compare_out"
        cmp_dir.mkdir()
        with self.assertRaises(FileNotFoundError):
            report.compare_data(self.dir / "missing_compare")
        with self.assertRaises(FileNotFoundError):
            report.compare_data(cmp_dir)

        (cmp_dir / "kolach_compare_metadata.json").write_text(json.dumps({
            "groups": {"groupA": ["m1", "m2"], "groupB": ["m3", "m4"]},
        }))
        write_tsv(cmp_dir / "kolach_compare_ko_enrichment.tsv",
                  ["feature", "description", "enrichment_score", "unadjusted_p_value", "adjusted_q_value",
                   "associated_groups", "p_groupA", "N_groupA", "p_groupB", "N_groupB"],
                  [["K00844", "hexokinase", "4.0", "0.0455", "0.0455", "groupA", "1.0", "2", "0.0", "2"],
                   ["K01623", "aldolase", "0.0", "1.0", "NA", "-", "0.5", "2", "0.5", "2"]])
        write_tsv(cmp_dir / "kolach_compare_module_enrichment.tsv",
                  ["feature", "description", "enrichment_score", "unadjusted_p_value", "adjusted_q_value",
                   "associated_groups", "p_groupA", "N_groupA", "p_groupB", "N_groupB"],
                  [["M00001", "Glycolysis", "3.5", "0.06", "0.12", "groupA", "1.0", "2", "0.0", "2"]])
        write_tsv(cmp_dir / "kolach_compare_pathway_enrichment.tsv",
                  ["feature", "description", "enrichment_score", "unadjusted_p_value", "adjusted_q_value",
                   "associated_groups", "p_groupA", "N_groupA", "p_groupB", "N_groupB"],
                  [["ko00010", "Glycolysis", "4.0", "0.04", "0.04", "groupA", "1.0", "2", "0.0", "2"]])

        out = report.build_report(self.run_dir, self.db, self.dir / "with_cmp.html", compare_dir=cmp_dir)
        html = out.read_text(encoding="utf-8")
        self.assertIn('enrichBlock("pathway", m.id)', html)
        payload = read_payload(out)
        cmp_data = payload["compare"]
        self.assertEqual(cmp_data["groups"], ["groupA", "groupB"])
        self.assertEqual(cmp_data["group_sizes"], {"groupA": 2, "groupB": 2})
        self.assertEqual(cmp_data["ko"]["K00844"]["g"], "groupA")
        self.assertAlmostEqual(cmp_data["ko"]["K00844"]["q"], 0.0455)
        self.assertEqual(cmp_data["ko"]["K00844"]["f"], {"groupA": 1.0, "groupB": 0.0})
        self.assertIsNone(cmp_data["ko"]["K01623"]["q"])
        self.assertEqual(cmp_data["ko"]["K01623"]["g"], "")
        self.assertIn("M00001", cmp_data["module"])
        self.assertIn("ko00010", cmp_data["pathway"])

        # A later KO-only comparison can leave earlier enrichment files behind.
        (cmp_dir / "kolach_compare_metadata.json").write_text(json.dumps({"features": {"ko": {}}}))
        current = report.compare_data(cmp_dir)
        self.assertIn("K00844", current["ko"])
        self.assertEqual(current["module"], {})
        self.assertEqual(current["pathway"], {})

        bad_cmp = self.dir / "bad_compare"
        bad_cmp.mkdir()
        write_tsv(bad_cmp / "kolach_compare_ko_enrichment.tsv", ["wrong_col", "score"], [["K00844", "1.0"]])
        with self.assertRaises(ValueError):
            report.compare_data(bad_cmp)

    def test_diagnostics_yield_pairwise_and_conflicts(self):
        self.write_run(
            genomes={"g1": "binA", "g2": "binA", "g3": "binA", "g4": "binB", "g5": "binB"},
            annotations=[
                ["g1", "K00844", "-", "hexokinase", "unanimous", "kofam,eggnog,deepkoala"],
                ["g2", "-", "K00844,K01623", "-", "conflict", "kofam,eggnog"],
                ["g3", "-", "-", "-", "unannotated", "-"],
                ["g4", "K99999", "K00036", "off-map priority", "conflict_priority", "kofam,deepkoala"],
                ["g5", "K00036", "-", "G6PD", "single_tool", "kofam"],
            ],
            evidence=[
                evidence_row("g1", "K00844", "kofam", "threshold_passing", bit="200"),
                evidence_row("g1", "K00844", "eggnog", "threshold_passing", bit="190"),
                evidence_row("g1", "K00844", "deepkoala", "threshold_passing", prob="0.98"),
                evidence_row("g2", "K00844", "kofam", "threshold_passing", bit="150"),
                evidence_row("g2", "K01623", "eggnog", "threshold_passing", bit="160"),
                evidence_row("g4", "K99999", "kofam", "threshold_passing", bit="140"),
                evidence_row("g4", "K00036", "deepkoala", "threshold_passing", prob="0.95"),
                evidence_row("g5", "K00036", "kofam", "threshold_passing", bit="180"),
            ],
        )
        data = report.collect_report_data(self.run_dir, self.db / kegg_maps.MAPS_CACHE)
        diag = data["diagnostics"]
        # Off-map gene g4 and unannotated g3 are counted in diagnostics.
        self.assertEqual(diag["overall"]["total"], 5)
        self.assertEqual(diag["overall"]["annotated"], 3)
        self.assertEqual(diag["overall"]["levels"]["unanimous"], 1)
        self.assertEqual(diag["overall"]["levels"]["conflict"], 1)
        self.assertEqual(diag["overall"]["levels"]["conflict_priority"], 1)
        self.assertEqual(diag["overall"]["levels"]["unannotated"], 1)
        self.assertEqual(diag["overall"]["levels"]["single_tool"], 1)
        self.assertEqual(diag["overall"]["tools"], {"kofam": 4, "eggnog": 2, "deepkoala": 2})

        pw = {(a, b): (both, agree, disagree, only_a, only_b)
              for a, b, both, agree, disagree, only_a, only_b in diag["overall"]["pairwise"]}
        # kofam vs eggnog: both on g1 (agree) and g2 (disagree); kofam-only on g4, g5.
        self.assertEqual(pw[("kofam", "eggnog")], (2, 1, 1, 2, 0))
        # kofam vs deepkoala: both on g1 (agree) and g4 (disagree); kofam-only on g2, g5.
        self.assertEqual(pw[("kofam", "deepkoala")], (2, 1, 1, 2, 0))
        # eggnog vs deepkoala: both on g1 (agree); eggnog-only g2; deepkoala-only g4.
        self.assertEqual(pw[("eggnog", "deepkoala")], (1, 1, 0, 1, 1))

        self.assertEqual(diag["per_genome"]["binA"]["total"], 3)
        self.assertEqual(diag["per_genome"]["binA"]["annotated"], 1)
        self.assertEqual(diag["per_genome"]["binB"]["total"], 2)
        self.assertEqual(diag["per_genome"]["binB"]["annotated"], 2)

        self.assertEqual(diag["conflicts_total"], 2)
        by_id = {row["id"]: row for row in diag["conflicts"]}
        self.assertEqual(set(by_id), {"g2", "g4"})
        self.assertEqual(by_id["g2"]["t"]["kofam"][0][0], "K00844")
        self.assertEqual(by_id["g2"]["t"]["eggnog"][0][0], "K01623")
        self.assertEqual(by_id["g4"]["a"], "K99999")
        self.assertEqual(by_id["g4"]["t"]["deepkoala"][0][0], "K00036")

    def test_metadata_join_and_xss_inert_rendering(self):
        self.write_run([
            ["g1", "K00844", "-", "hexokinase", "unanimous", "kofam"],
            ["g2", "K00036", "-", "G6PD", "unanimous", "kofam"],
        ], genomes={"g1": "binA", "g2": "binB"})
        meta_path = self.dir / "meta.tsv"
        write_tsv(meta_path, ["genome", "completeness", "taxonomy"], [
            ["binA", "98.5", "d__Bacteria;</script><img onerror=alert(1)>"],
        ])
        out = self.dir / "report.html"
        with self.assertWarns(UserWarning):
            report.build_report(self.run_dir, self.db, out, metadata=meta_path)
        html = out.read_text(encoding="utf-8")
        # Inert JSON escaping: raw </script> never appears inside the embedded JSON script block.
        script_body = html.split('<script id="kolach-data" type="application/json">', 1)[1].split("</script>", 1)[0]
        self.assertNotIn("</script>", script_body)
        self.assertNotIn("<img", script_body)
        payload = json.loads(script_body)
        self.assertEqual(payload["metadata"]["columns"], ["completeness", "taxonomy"])
        self.assertEqual(payload["metadata"]["genomes"]["binA"]["completeness"], "98.5")
        self.assertEqual(payload["metadata"]["genomes"]["binB"]["completeness"], "-")
        # Self-contained: no external CDN script or stylesheet links.
        self.assertNotIn("<script src=", html)
        self.assertNotIn("<link rel=\"stylesheet\" href=\"http", html)
        # Key UI controls exist in rendered HTML, including matrix default fallback and candidate column.
        for marker in ('id="matrixTab"', 'id="diagTab"', 'id="colorMode"', 'id="genomeMeta"',
                       'function audit()', 'DATA.meta.has_modules ? "modules" : "pathways"',
                       'title="single_tool_with_candidate + dual_candidate"'):
            self.assertIn(marker, html)


if __name__ == "__main__":
    unittest.main()
