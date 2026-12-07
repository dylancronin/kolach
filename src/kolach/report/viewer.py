"""Build the interactive KEGG pathway viewer (`kolach_pathways.html`) for an annotate run.

Every KEGG map in the `kegg_maps.json` cache is listed in a searchable index.
Maps with at least one called KO are embedded with their KGML geometry and drawn
as SVG in the browser: each ortholog box (or reaction line on global and
overview maps) is coloured by the genome's best status over the box's KOs:

- ``accepted``: some gene's ``accepted_ko`` is one of the box's KOs;
- ``alternative``: no accepted call, but some gene lists one in ``alternative_kos``;
- ``absent``: neither (kept apart when a tool reported a below-threshold hit).

This is the same "any KO of the entry" rule KEGG Mapper and anvi'o's
`anvi-draw-kegg-pathways` use to colour a box. Per-gene evidence from
`kolach_evidence.tsv` and KEGG module completeness from
`kolach_kegg_modules.tsv` (with its thresholds) are embedded for drill-down.

The EMERGE pathways (kolach's bundled reaction/pathway rules, scored by
`kolach.metabolism.evaluate`) are embedded too: their calls from
`kolach_metabolic_pathways.tsv` when the run has them (with GraftM marker
refinements), otherwise scored here from the accepted KOs alone.
"""

from collections import defaultdict
from datetime import datetime, timezone
import json
import math
from pathlib import Path
import re

from kolach import package_version
from kolach.run.genomes import GENE_ID_SEPARATOR
from kolach.kegg.maps import MAPS_CACHE, hierarchy_kos, load_kegg_maps
from kolach.run.layout import ANNOTATIONS, PER_GENOME_DIR, output_path, read_path
from kolach.run.manifest import RUN_MANIFEST, sha256
from kolach.run.metadata import metadata_for_report
from kolach.metabolism.evaluate import (
    DATA_DIR as RULES_DIR, evaluate_pathway, expression_tokens, load_rules, route_passes_thresholds, route_score,
)
from kolach.methods.graftm import MARKER_FEATURES
from kolach.report.genome_layout import PRODIGAL_GFF, genome_layout

REPORT_FILE = "kolach_pathways.html"
GENOME_PLOT_FILE = "kolach_genome_plot.html"
TEMPLATE = Path(__file__).parent / "data" / "viewer.html"
DATA_PLACEHOLDER = "__KOLACH_REPORT_JSON__"
# Layered graph layout for the untangled map and module views (MIT; see THIRD_PARTY_LICENSES.txt).
DAGRE = Path(__file__).parent / "data" / "dagre-0.8.5.min.js"
DAGRE_PLACEHOLDER = "/*__DAGRE__*/"
KO_TOKEN = re.compile(r"\bK\d{5}\b")
MODULE_ID = re.compile(r"M\d{5}")
FEATURE_ID = re.compile(r"K\d{5,6}")
ACCEPTED, ALTERNATIVE, ABSENT = "accepted", "alternative", "absent"
EVIDENCE_FIELDS = [
    "ko", "method", "bit_score", "e_value", "score_type", "bit_score_threshold", "e_value_threshold",
    "deepkoala_probability", "deepkoala_threshold", "original_status", "cross_method_status",
]
MODULE_FIELDS = ["called", "reaction_coverage", "ko_coverage", "strict_step_completeness", "steps_needed",
                 "supporting_features", "missing_features"]
DEFAULT_THRESHOLDS = {"reaction_threshold": 0.7, "ko_threshold": 0.6}
PATHWAYS_TABLE = "kolach_metabolic_pathways.tsv"
LABELS_TABLE = "kolach_specialisations.tsv"
MARKERS_TABLE = "kolach_graftm_markers.tsv"
SPECIALISATION_METADATA = "kolach_specialisation_metadata.json"
# General function categories of the genome plot, by EMERGE pathway group (in
# the plot's fixed colour order; groups not listed fall into "Other functions").
# Eight at most: the plot's categorical palette has eight validated colours.
EMERGE_CATEGORIES = {
    "Nitrogen cycling": ("nitrogen_redox", "urea_degradation"),
    "Sulfur cycling": ("sulfur_redox",),
    "Carbon fixation": ("Calvin_Benson", "rTCA", "Wood_Ljungdahl", "Fuchs_Holo", "HPHB_DCHB", "reductive_glycine"),
    "Methane metabolism": ("methanogenesis", "hydrogenotrophic_methanogenesis", "acetoclastic_methanogenesis",
                           "methylotrophic_methanogenesis", "carbon_redox"),
    "Fermentation and acetogenesis": ("acetogenesis", "ethanol_fermentation", "lactate_fermentation",
                                      "propionate_fermentation", "butanoate_fermentation"),
    "Sugar degradation": ("xylose_degradation", "lactose_degradation", "galactose_degradation",
                          "sucrose_degradation", "fructose_degradation", "mannose_degradation",
                          "fucose_degradation", "galacturonic_acid_degradation", "glycerol_degradation"),
    "Polysaccharide degradation (CAZy)": (),
    "Other functions": ("chemotaxis", "flagella_assembly", "phosphorous_redox"),
}
OTHER_CATEGORY = "Other functions"
LABEL_FIELDS = ["specialisation", "nitrogen_specialisation", "sulfur_specialisation"]
CAZY_TABLE = "kolach_cazy_substrates.tsv"
# Per-gene dbCAN columns of kolach_annotations.tsv embedded for CAZyme genes.
CAZY_FIELDS = ["dbcan_id", "dbcan_sub_id", "dbcan_sub_substrate", "dbcan_family_ec", "dbcan_sub_ec",
               "dbcan_cazy_id", "dbcan_methods", "dbcan_tools_count"]
MARKER_FIELDS = ["package", "gate_ko", "gate_source", "placement", "marker", "feature", "status", "unresolved_reason"]
CONSENSUS_LEVELS = (
    "unanimous", "majority", "single_tool", "single_tool_with_candidate",
    "dual_candidate", "conflict", "conflict_priority", "unannotated",
)
DIAGNOSTIC_TOOLS = ("kofam", "eggnog", "deepkoala")
TOOL_PAIRS = (("kofam", "eggnog"), ("kofam", "deepkoala"), ("eggnog", "deepkoala"))
COMPARE_FEATURES = ("ko", "pathway", "module", "specialisation", "cazy")
PASSING_STATUSES = frozenset({"threshold_passing", "heuristic_rescued"})
MAX_CONFLICT_ROWS = 5000


def entry_status(kos, accepted: set, alternative: set) -> str:
    """Best status of a map entry over its KOs (accepted > alternative > absent)."""
    if any(ko in accepted for ko in kos):
        return ACCEPTED
    if any(ko in alternative for ko in kos):
        return ALTERNATIVE
    return ABSENT


def _kos(value) -> list[str]:
    return KO_TOKEN.findall(value or "")


def _missing(value) -> bool:
    return value is None or value.strip() in ("", "-")


# ---------------------------------------------------------------------------
# Inputs
# ---------------------------------------------------------------------------

def _rows(path, columns=None) -> list[dict]:
    from kolach.utils.tables import read_table

    table = read_table(path)
    names = [name for name in (columns or table.columns) if name in table.columns]
    return table.select(names).to_dicts()


def _json_object(path: Path) -> dict:
    try:
        data = json.loads(path.read_text(encoding="utf-8"))
    except (OSError, ValueError):
        return {}
    return data if isinstance(data, dict) else {}


def _specialisation_sources(input_dir, manifest, specialisation, gene_ids):
    """Select metadata and marker sources whose specialisation belongs to this annotation."""
    if specialisation is False:
        return False, {}, []
    root_metadata = read_path(input_dir, SPECIALISATION_METADATA)
    inputs = manifest.get("inputs") or []
    names = {entry["genome"] for entry in inputs if isinstance(entry, dict) and entry.get("genome")}
    if not names:
        annotations_path = read_path(input_dir, ANNOTATIONS)
        if annotations_path.is_file():
            rows = _rows(annotations_path, ["gene_id", "genome"])
            if rows and "genome" in rows[0]:
                names = {row["genome"] for row in rows if row.get("genome")}
    nested = sorted(path for path in (input_dir / PER_GENOME_DIR).glob("*")
                    if path.name in names and path.is_dir())
    manifest_path = input_dir / RUN_MANIFEST
    root = _json_object(root_metadata)
    # A fresh standalone specialise can add current tables after annotate has completed.
    after_annotate = bool(manifest and root and root_metadata.stat().st_mtime_ns > manifest_path.stat().st_mtime_ns)
    dirs = nested if nested and (len(inputs) > 1 or not inputs) and not after_annotate and not root else [input_dir]
    if (manifest.get("settings") or {}).get("add_specialisations") is False and specialisation is None:
        if not after_annotate or not ((root.get("inputs") or {}).get("annotations") or {}).get("sha256"):
            return False, {}, []
    if dirs == nested:
        outputs = manifest.get("outputs") or {}
        path = read_path(input_dir, ANNOTATIONS)
        expected = (outputs.get(path.relative_to(input_dir).as_posix()) or {}).get("sha256")
        if expected and (not path.is_file() or sha256(path) != expected):
            return False, {}, []

    metadata, markers = {}, []
    for directory in dirs:
        record = root if directory == input_dir else _json_object(read_path(directory, SPECIALISATION_METADATA))
        expected = ((record.get("inputs") or {}).get("annotations") or {}).get("sha256")
        annotations = read_path(directory, ANNOTATIONS)
        if expected and (not annotations.is_file() or sha256(annotations) != expected):
            return False, {}, []
        if not metadata:
            metadata = record
        combined_markers = read_path(input_dir, MARKERS_TABLE)
        if directory == input_dir and combined_markers.is_file():
            markers.append((combined_markers, ""))
        elif directory == input_dir and len(names) > 1:
            for name in sorted(names):
                markers.append((read_path(input_dir, MARKERS_TABLE, genome=name), name + GENE_ID_SEPARATOR))
        else:
            prefix = "" if directory == input_dir else directory.name + GENE_ID_SEPARATOR
            markers.append((read_path(directory, MARKERS_TABLE), prefix))
    return True, metadata, markers


def _specialisation_groups_match(input_dir, genome_of, metadata, marker_sources):
    """Check the grouping that produced the tables against the grouping being displayed."""
    recorded = (metadata.get("inputs") or {}).get("genome_map") or {}
    if metadata.get("genome_column"):
        column = metadata["genome_column"]
        return genome_of == {row["gene_id"]: row.get(column)
                             for row in _rows(read_path(input_dir, ANNOTATIONS), ["gene_id", column])}
    if recorded.get("path"):
        path = Path(recorded["path"])
    elif metadata.get("genome_id"):
        return set(genome_of.values()) == {str(metadata["genome_id"])}
    else:
        return True
    if not path.is_file() or (recorded.get("sha256") and sha256(path) != recorded["sha256"]):
        return False
    grouping = {row["gene_id"]: row["genome"] for row in _rows(path, ["gene_id", "genome"])}
    return all(grouping.get(gene) == genome for gene, genome in genome_of.items())


def gene_genomes(input_dir: Path, gene_ids, modules_rows, metadata, gene_genome_map=None,
                 genome_id=None, *, manifest=None) -> dict[str, str]:
    """Genome of every gene, using caller overrides followed by recorded assignments."""
    if not gene_ids:
        return {}
    manifest = _json_object(input_dir / RUN_MANIFEST) if manifest is None else manifest
    settings = manifest.get("settings") or {}
    inputs = manifest.get("inputs") or []
    recorded_name = inputs[0].get("genome") if len(inputs) == 1 and isinstance(inputs[0], dict) else None
    recorded_map = manifest.get("gene_genome_map") or {}
    map_path = Path(gene_genome_map).expanduser() if gene_genome_map else None
    digest = None
    if map_path is None and not genome_id:
        if recorded_map.get("path") or settings.get("gene_genome_map"):
            map_path = Path(recorded_map.get("path") or settings["gene_genome_map"]).expanduser()
            digest = recorded_map.get("sha256")
        elif settings.get("genome_id"):
            genome_id = settings["genome_id"]
        else:
            annotations_path = read_path(input_dir, ANNOTATIONS)
            if annotations_path.is_file():
                embedded = _rows(annotations_path, ["gene_id", "genome"])
                if embedded and "genome" in embedded[0]:
                    mapping = {row["gene_id"]: row["genome"] for row in embedded}
                    unmapped = [gene for gene in gene_ids if not mapping.get(gene)]
                    if not unmapped:
                        return {gene: mapping[gene] for gene in gene_ids}
            recorded = ((metadata.get("inputs") or {}).get("genome_map") or {}).get("path")
            if recorded:
                map_path = Path(recorded)
    if map_path is not None:
        if not map_path.is_file():
            raise FileNotFoundError(f"gene-genome map {map_path} not found")
        if digest and sha256(map_path) != digest:
            raise ValueError(f"Recorded gene-genome map {map_path} has changed. "
                             "Pass --gene-genome-map explicitly to use the current map.")
        mapping = {row["gene_id"]: row["genome"] for row in _rows(map_path, ["gene_id", "genome"])}
        unmapped = [gene for gene in gene_ids if gene not in mapping]
        if unmapped:
            raise ValueError(f"{len(unmapped)} gene(s) of kolach_annotations.tsv are missing from {map_path}, "
                             f"e.g. {unmapped[:3]}")
        return {gene: mapping[gene] for gene in gene_ids}
    names = {row["genome"] for row in modules_rows if row.get("genome")}
    if genome_id:
        name = str(genome_id)
    elif metadata.get("genome_id") and not metadata.get("genome_column"):
        name = str(metadata["genome_id"])
    elif recorded_name:
        name = str(recorded_name)
    elif len(names) == 1:
        name = names.pop()
    else:
        name = input_dir.resolve().name
    return {gene: name for gene in gene_ids}


# ---------------------------------------------------------------------------
# Map geometry for the viewer
# ---------------------------------------------------------------------------

def _label(entry, graphic, ko_info, metabolic: bool, compounds: dict) -> str:
    kind = entry["type"]
    if kind == "ortholog":
        for ko in entry.get("kos", []):
            info = ko_info.get(ko)
            if not info:
                continue
            if metabolic and info["ec"]:
                return info["ec"].split()[0]
            if info["symbol"]:
                return info["symbol"].split(",")[0].strip()
        return graphic.get("label", "").rstrip(".")
    if kind == "map":
        # Links to non-KO maps carry raw labels such as "PATH:map07020(D00140)".
        return re.sub(r"^PATH:", "", graphic.get("label", ""))
    if kind == "compound":
        for name in entry["names"]:
            if name in compounds:
                return compounds[name]
        return graphic.get("label", "")
    return graphic.get("label", "")


def map_nodes(record: dict, ko_info: dict, compounds: dict) -> tuple[list[dict], list[list], list[float]]:
    """Viewer nodes, reaction edges and drawing bounds [x0, y0, x1, y1] of one cached map."""
    metabolic = record.get("category", "").startswith("09100") and record.get("kind") == "standard"
    nodes, bounds = [], [float("inf"), float("inf"), float("-inf"), float("-inf")]

    def extend(x0, y0, x1, y1):
        bounds[0], bounds[1] = min(bounds[0], x0), min(bounds[1], y0)
        bounds[2], bounds[3] = max(bounds[2], x1), max(bounds[3], y1)

    for entry in record["entries"]:
        for graphic in entry["graphics"]:
            node = {"i": entry["id"], "t": entry["type"][:1], "s": graphic["shape"],
                    "l": _label(entry, graphic, ko_info, metabolic, compounds)}
            if entry.get("kos"):
                node["k"] = entry["kos"]
            if entry.get("components"):
                node["cm"] = entry["components"]
            if entry["type"] == "map":
                linked = [name.removeprefix("path:") for name in entry["names"] if name.startswith("path:")]
                if linked:
                    node["r"] = "ko" + linked[0][-5:]
            elif entry["type"] == "compound" and entry["names"]:
                node["r"] = entry["names"][0]
            if "coords" in graphic:
                coords = graphic["coords"]
                node["c"] = coords
                if coords:
                    extend(min(coords[0::2]), min(coords[1::2]), max(coords[0::2]), max(coords[1::2]))
            elif "x" in graphic and "y" in graphic:
                node.update(x=graphic["x"], y=graphic["y"], w=graphic.get("w", 0), h=graphic.get("h", 0))
                half_w, half_h = node["w"] / 2, node["h"] / 2
                extend(node["x"] - half_w, node["y"] - half_h, node["x"] + half_w, node["y"] + half_h)
            else:
                continue
            nodes.append(node)

    edges = []
    if record.get("kind") == "standard":
        for reaction in record.get("reactions", []):
            for substrate in reaction["substrates"]:
                for product in reaction["products"]:
                    edges.append([substrate, reaction["entry"], product, int(reaction["reversible"])])
    if bounds[0] == float("inf"):
        bounds = [0, 0, 100, 100]
    return nodes, edges, bounds


# ---------------------------------------------------------------------------
# EMERGE pathways
# ---------------------------------------------------------------------------

def _split(value) -> list[str]:
    return [] if _missing(value) else [token for token in value.split(";") if token]


def _features(value) -> list[str]:
    """KO and refined-marker IDs of a feature list; anything else is dropped."""
    return [token for token in _split(value) if FEATURE_ID.fullmatch(token)]


def _coverage(value) -> float:
    """A coverage cell as a number in [0, 1]; blank, NA or malformed values count as 0."""
    try:
        number = float(value)
    except (TypeError, ValueError):
        return 0.0
    return min(max(number, 0.0), 1.0) if number == number else 0.0


def _rule_files(metadata: dict) -> tuple[Path, Path]:
    """The reaction and pathway rules the run used (as recorded), else the bundled ones."""
    import hashlib

    inputs = metadata.get("inputs") or {}
    files = []
    for name in ("reactions", "pathways"):
        recorded = inputs.get(name) or {}
        path = Path(recorded["path"]) if recorded.get("path") else None
        if (path is not None and path.is_file() and recorded.get("sha256")
                and hashlib.sha256(path.read_bytes()).hexdigest() == recorded["sha256"]):
            files.append(path)
        else:
            files.append(RULES_DIR / f"{name}.tsv")
    return files[0], files[1]


def _pathway_score(rule, features, thresholds) -> dict:
    """One genome/pathway call plus each route's coverages, from the features on the pathway."""
    result = evaluate_pathway(rule, features, thresholds["reaction_threshold"], thresholds["ko_threshold"])
    routes = []
    for route in rule.routes:
        reaction_coverage, ko_coverage, _ = route_score(rule, route, features)
        routes.append([round(reaction_coverage, 4), round(ko_coverage, 4), route_passes_thresholds(
            reaction_coverage, ko_coverage, thresholds["reaction_threshold"], thresholds["ko_threshold"])])
    return {"result": result, "routes": routes}


def emerge_pathway_data(input_dir: Path, use: bool, metadata: dict, genome_names: list, accepted: dict,
                        thresholds: dict, gene_genome: dict, marker_sources) -> dict:
    """Rules, per-genome calls, genome labels and GraftM marker rows of the EMERGE pathways.

    With the run's `kolach_metabolic_pathways.tsv`, the features each row
    reports (supporting features plus the signature features it found) are
    exactly the genome's features on that pathway, so the rule is re-scored
    from them to get every route's coverages; `ok` records whether that
    reproduces the run's call. Without the table, pathways are scored from the
    accepted KOs (no GraftM refinements).
    """
    from kolach.utils.tables import read_table

    reactions_file, pathways_file = _rule_files(metadata if use else {})
    rules = load_rules(reactions_file, pathways_file)
    rows = read_table(pathways_file).to_dicts()
    reaction_rows = read_table(reactions_file).to_dicts()
    definitions = {(row["pathway"], row["reaction_id"]): row["definition"] for row in reaction_rows}
    by_id = {rule.pathway_id: rule for rule in rules}
    tokens = {rule.pathway_id: set().union(*(expression_tokens(e) for e in rule.reactions.values()),
                                           expression_tokens(rule.signature) if rule.signature else set())
              for rule in rules}
    defs = {}
    for row, rule in zip(rows, rules):
        reaction_ids = sorted(rule.reactions, key=lambda r: (len(r), r))
        defs[rule.pathway_id] = {
            "grp": row["pathway"], "sub": row["subpathway"], "rt": [list(route) for route in rule.routes],
            "rx": {r: definitions[row["pathway"], r] for r in reaction_ids},
            "sig": row.get("signature_definition", "").strip(), "sign": row.get("signature_gene_name", "").strip(),
        }

    table_path = read_path(input_dir, PATHWAYS_TABLE)
    table = _rows(table_path) if use and table_path.is_file() else []
    selected = set(genome_names)
    # Genomes of the table that the report does not cover (e.g. renamed with --genome-id).
    unmatched = sorted({row.get("genome") or "" for row in table} - selected)
    if table and not any(row.get("genome") in selected for row in table):
        table = []
    calls = {name: {} for name in genome_names}
    skipped = 0
    if table:
        for row in table:
            genome, pathway = row.get("genome"), row.get("pathway")
            if genome not in selected:
                continue
            rule = by_id.get(pathway)
            if rule is None:
                skipped += 1
                continue
            signature = expression_tokens(rule.signature) if rule.signature else set()
            features = set(_features(row.get("supporting_features"))) | (
                signature - set(_split(row.get("missing_signature_features"))))
            score = _pathway_score(rule, features, thresholds)
            result = score["result"]
            called = str(row.get("called", "")).strip().lower() in ("true", "1")
            # Older versions left the route empty when nothing was found.
            same_route = result["ko_coverage_route"] == row.get("ko_coverage_route") or not result["reaction_coverage"]
            ok = (result["called"] == called and same_route
                  and abs(result["reaction_coverage"] - _coverage(row.get("reaction_coverage"))) < 1e-6
                  and abs(result["ko_coverage"] - _coverage(row.get("ko_coverage"))) < 1e-6)
            calls[genome][pathway] = {
                "c": called, "rc": _coverage(row.get("reaction_coverage")), "kc": _coverage(row.get("ko_coverage")),
                "sg": str(row.get("signature_present", "")).strip().lower() in ("true", "1"),
                "rt": row.get("ko_coverage_route") or "", "f": sorted(features),
                "m": _features(row.get("missing_features")), "ms": _features(row.get("missing_signature_features")),
                "as": row.get("assessment") or "", "rs": score["routes"], "ok": ok,
            }
        source = "run"
    else:
        for genome in genome_names:
            for rule in rules:
                features = accepted[genome] & tokens[rule.pathway_id]
                score = _pathway_score(rule, features, thresholds)
                result = score["result"]
                calls[genome][rule.pathway_id] = {
                    "c": result["called"], "rc": result["reaction_coverage"], "kc": result["ko_coverage"],
                    "sg": result["signature_present"], "rt": result["ko_coverage_route"], "f": sorted(features),
                    "m": _split(result["missing_features"]), "ms": _split(result["missing_signature_features"]),
                    "as": "", "rs": score["routes"], "ok": True,
                }
        source = "accepted"

    labels = {}
    labels_path = read_path(input_dir, LABELS_TABLE)
    if use and table and labels_path.is_file():
        for row in _rows(labels_path):
            if row.get("genome") in selected:
                labels[row["genome"]] = {name: row.get(name) or "" for name in LABEL_FIELDS}

    markers = []
    if use and table:
        genome_index = {name: index for index, name in enumerate(genome_names)}
        seen = set()
        for path, prefix in marker_sources:
            if not path.is_file():
                continue
            for row in _rows(path):
                gene = prefix + (row.get("gene_id") or "")
                genome = gene_genome.get(gene)
                if genome not in genome_index or (gene, row.get("package")) in seen:
                    continue
                seen.add((gene, row.get("package")))
                markers.append([gene, genome_index[genome], *[row.get(name) or "" for name in MARKER_FIELDS]])

    return {
        "source": source, "order": [rule.pathway_id for rule in rules], "rules": defs, "calls": calls,
        "labels": labels, "markers": {feature: name for name, feature in MARKER_FEATURES.items()},
        "categories": list(EMERGE_CATEGORIES),
        "cat_of": {rule["grp"]: next((name for name, groups in EMERGE_CATEGORIES.items() if rule["grp"] in groups),
                                     OTHER_CATEGORY) for rule in defs.values()},
        "unmatched": unmatched, "gm": markers, "gm_fields": ["gene_id", "g", *MARKER_FIELDS], "skipped": skipped,
        "rules_source": str(pathways_file),
    }


# ---------------------------------------------------------------------------
# dbCAN CAZymes and CAZy substrates
# ---------------------------------------------------------------------------

def cazy_data(input_dir: Path, use: bool, annotations: list, genome_of: dict, genome_names: list):
    """dbCAN CAZyme genes and genome-level CAZy substrate calls, or None without dbCAN columns.

    Substrates are called here with kolach's own rules (`metabolism.cazy`: DRAM2
    family;EC pairs, the same calls `--add-specialisations` makes), so runs
    without the specialisation step get them too. A run's
    `kolach_cazy_substrates.tsv` is compared with them; `stale` counts the
    substrates whose call differs (an older rule set).
    """
    from kolach.metabolism import cazy

    if not annotations or "dbcan_id" not in annotations[0]:
        return None
    genome_index = {name: index for index, name in enumerate(genome_names)}
    genes, pairs, malformed = [], {name: {} for name in genome_names}, 0
    for row in annotations:
        genome = genome_of[row["gene_id"]]
        if genome not in genome_index:
            continue
        family_ec = row.get("dbcan_family_ec") or ""
        if _missing(row.get("dbcan_id")) and _missing(family_ec):
            continue
        try:
            gene_pairs = cazy.gene_pairs(family_ec)
        except ValueError:
            gene_pairs, malformed = set(), malformed + 1
        pairs[genome][row["gene_id"]] = gene_pairs
        genes.append([row["gene_id"], genome_index[genome],
                      *["" if _missing(row.get(name)) else row[name] for name in CAZY_FIELDS],
                      "" if _missing(row.get("accepted_ko")) else row["accepted_ko"],
                      "" if _missing(row.get("definition")) else row["definition"], sorted(gene_pairs)])
    rules = cazy.load_cazy_rules()
    groups = cazy.substrate_groups(rules)
    # The same matching as cazy.call_substrates, keeping the pairs as a list
    # (its table joins "FAMILY;EC:x" pairs with ";").
    calls = {name: {} for name in genome_names}
    for group, aliases in groups.items():
        wanted = set().union(*(rules[alias] for alias in aliases))
        for genome in genome_names:
            matched = {gene: found & wanted for gene, found in pairs[genome].items() if found & wanted}
            found = sorted(set().union(*matched.values())) if matched else []
            calls[genome][group] = [bool(found), found, sorted(matched)]

    stale = 0
    table_path = read_path(input_dir, CAZY_TABLE)
    if use and table_path.is_file():
        for row in _rows(table_path):
            call = calls.get(row.get("genome"), {}).get(row.get("substrate"))
            if call is not None and (str(row.get("called", "")).lower() == "true") != call[0]:
                stale += 1
    return {
        "order": list(groups),
        "subs": {group: {"rules": [[alias, sorted(rules[alias])] for alias in aliases],
                         "poly": group in cazy.POLYMER_GROUPS} for group, aliases in groups.items()},
        "sig": sorted(cazy.signature_pairs(rules)),
        "calls": calls, "genes": genes,
        # pairs: the gene's normalised family;EC pairs as the substrate calls read them (none if malformed).
        "fields": ["gene_id", "g", *CAZY_FIELDS, "accepted_ko", "definition", "pairs"],
        "stale": stale, "malformed": malformed, "source": cazy.RULES_SOURCE["repository"],
    }


# ---------------------------------------------------------------------------
# Compare enrichment overlay & diagnostics
# ---------------------------------------------------------------------------

def _finite_float(value):
    if value is None:
        return None
    text = str(value).strip()
    if not text or text in ("-", "NA", "NaN", "nan"):
        return None
    try:
        number = float(text)
    except ValueError:
        return None
    return number if math.isfinite(number) else None


def compare_data(compare_dir) -> dict | None:
    """Load `kolach compare` enrichment tables for KEGG map and feature overlays."""
    if compare_dir is None:
        return None
    from kolach.utils.tables import read_table

    directory = Path(compare_dir).expanduser()
    if not directory.is_dir():
        raise FileNotFoundError(f"compare directory {directory} not found")

    meta = _json_object(directory / "kolach_compare_metadata.json")
    groups = sorted((meta.get("groups") or {}).keys())
    group_sizes = {group: len(members) for group, members in (meta.get("groups") or {}).items()
                   if isinstance(members, list)}
    tables = {}
    found_any = False
    for feature_type in COMPARE_FEATURES:
        path = directory / f"kolach_compare_{feature_type}_enrichment.tsv"
        if not path.is_file():
            continue
        found_any = True
        table = read_table(path, required=("feature",))
        cols = list(table.columns)
        table_groups = [col[2:] for col in cols if col.startswith("p_") and f"N_{col[2:]}" in cols]
        if table_groups and not groups:
            groups = table_groups
        elif table_groups:
            for grp in table_groups:
                if grp not in groups:
                    groups.append(grp)
        entries = {}
        for row in table.to_dicts():
            feature = (row.get("feature") or "").strip()
            if not feature:
                continue
            fractions = {}
            for grp in table_groups:
                frac = _finite_float(row.get(f"p_{grp}"))
                if frac is not None:
                    fractions[grp] = round(frac, 4)
                if grp not in group_sizes:
                    size = _finite_float(row.get(f"N_{grp}"))
                    if size is not None:
                        group_sizes[grp] = int(round(size))
            assoc = (row.get("associated_groups") or "").strip()
            if assoc == "-":
                assoc = ""
            score = _finite_float(row.get("enrichment_score"))
            pval = _finite_float(row.get("unadjusted_p_value"))
            qval = _finite_float(row.get("adjusted_q_value"))
            entries[feature] = {
                "s": round(score, 6) if score is not None else None,
                "p": pval,
                "q": qval,
                "g": assoc,
                "f": fractions,
            }
        tables[feature_type] = entries
    if not found_any:
        raise FileNotFoundError(f"no kolach_compare_*_enrichment.tsv tables found in {directory}")
    return {
        "groups": groups,
        "group_sizes": group_sizes,
        **{feature_type: tables.get(feature_type, {}) for feature_type in COMPARE_FEATURES},
    }


def _pairwise_summary(gene_ids, tool_calls: dict) -> tuple[dict, list]:
    tool_counts = {tool: 0 for tool in DIAGNOSTIC_TOOLS}
    pair_stats = {pair: [0, 0, 0, 0, 0] for pair in TOOL_PAIRS}  # both, agree, disagree, only_a, only_b
    for gene_id in gene_ids:
        calls = tool_calls.get(gene_id) or {}
        for tool in DIAGNOSTIC_TOOLS:
            if calls.get(tool):
                tool_counts[tool] += 1
        for a, b in TOOL_PAIRS:
            ka = calls.get(a) or set()
            kb = calls.get(b) or set()
            if ka and kb:
                pair_stats[(a, b)][0] += 1
                if ka & kb:
                    pair_stats[(a, b)][1] += 1
                else:
                    pair_stats[(a, b)][2] += 1
            elif ka:
                pair_stats[(a, b)][3] += 1
            elif kb:
                pair_stats[(a, b)][4] += 1
    pairwise = [[a, b, *pair_stats[(a, b)]] for a, b in TOOL_PAIRS]
    return tool_counts, pairwise


def diagnostics_data(gene_rows: dict, genome_of: dict, genome_names: list, tool_calls: dict,
                     conflict_evidence: dict) -> dict:
    """Per-genome and overall annotation yield, consensus levels, pairwise agreement, and conflict genes."""
    genome_index = {name: idx for idx, name in enumerate(genome_names)}
    per_genome_ids = {name: [] for name in genome_names}
    per_genome = {
        name: {"total": 0, "annotated": 0, "levels": {lvl: 0 for lvl in CONSENSUS_LEVELS}}
        for name in genome_names
    }
    overall_levels = {lvl: 0 for lvl in CONSENSUS_LEVELS}
    overall_total = 0
    overall_annotated = 0
    conflicts = []
    conflicts_total = 0

    for gene_id, (row, calls, alternatives) in gene_rows.items():
        genome = genome_of[gene_id]
        per_genome_ids[genome].append(gene_id)
        stats = per_genome[genome]
        stats["total"] += 1
        overall_total += 1
        if calls:
            stats["annotated"] += 1
            overall_annotated += 1
        level = (row.get("consensus_level") or "").strip() or ("unannotated" if not calls else "unknown")
        stats["levels"][level] = stats["levels"].get(level, 0) + 1
        overall_levels[level] = overall_levels.get(level, 0) + 1

        if level in ("conflict", "conflict_priority"):
            conflicts_total += 1
            if len(conflicts) < MAX_CONFLICT_ROWS:
                ev_by_tool = conflict_evidence.get(gene_id) or {}
                if not ev_by_tool:
                    # Fallback to per-tool KO columns in kolach_annotations.tsv when evidence table is absent.
                    for tool in DIAGNOSTIC_TOOLS:
                        raw = row.get(f"{tool}_ko")
                        if not _missing(raw):
                            ev_by_tool[tool] = [[ko, None, None, "called", ""] for ko in _kos(raw)]
                conflicts.append({
                    "id": gene_id,
                    "g": genome_index[genome],
                    "c": level,
                    "a": calls[0] if calls else "",
                    "x": alternatives,
                    "d": "" if _missing(row.get("definition")) else row["definition"],
                    "m": "" if _missing(row.get("evidence")) else row["evidence"],
                    "t": ev_by_tool,
                })

    overall_tool_counts, overall_pairwise = _pairwise_summary(gene_rows.keys(), tool_calls)
    for name in genome_names:
        tc, pw = _pairwise_summary(per_genome_ids[name], tool_calls)
        per_genome[name]["tools"] = tc
        per_genome[name]["pairwise"] = pw

    return {
        "levels": list(CONSENSUS_LEVELS),
        "tools": list(DIAGNOSTIC_TOOLS),
        "overall": {
            "total": overall_total,
            "annotated": overall_annotated,
            "levels": overall_levels,
            "tools": overall_tool_counts,
            "pairwise": overall_pairwise,
        },
        "per_genome": per_genome,
        "conflicts": conflicts,
        "conflicts_total": conflicts_total,
    }


# ---------------------------------------------------------------------------
# Report
# ---------------------------------------------------------------------------

def collect_report_data(input_dir, maps_cache, *, hierarchy_json=None, modules_cache=None, genomes=None,
                        gene_genome_map=None, genome_id=None, specialisation=None, layout=False, gffs=None,
                        contigs=None, compare_dir=None, metadata=None) -> dict:
    """Everything the viewer embeds, as one JSON-serialisable dict.

    Without `maps_cache` no KEGG map is listed. `layout=True` adds the gene
    positions of the genome plot (from `gffs`/`contigs`, else the run's GFFs).

    `specialisation=False` ignores module tables and specialisation metadata in
    `input_dir`. None uses tables whose provenance matches the current annotation,
    or legacy tables with no metadata when the run manifest does not rule them out.
    """
    input_dir = Path(input_dir)
    annotations_path = read_path(input_dir, ANNOTATIONS)
    if not annotations_path.is_file():
        raise FileNotFoundError(f"{annotations_path} not found; run `kolach annotate` first")
    cache = load_kegg_maps(maps_cache) if maps_cache else {"maps": {}}
    ko_info = hierarchy_kos(hierarchy_json) if hierarchy_json and Path(hierarchy_json).is_file() else {}
    compounds = cache.get("compounds", {})

    annotations = _rows(annotations_path, ["gene_id", "accepted_ko", "alternative_kos", "definition",
                                           "consensus_level", "evidence", "kofam_ko", "deepkoala_ko", "eggnog_ko",
                                           *CAZY_FIELDS])
    modules_path = read_path(input_dir, "kolach_kegg_modules.tsv")
    manifest = _json_object(input_dir / RUN_MANIFEST)
    gene_ids = [row["gene_id"] for row in annotations]
    use, spec_metadata, marker_sources = _specialisation_sources(input_dir, manifest, specialisation, gene_ids)
    modules_rows = _rows(modules_path) if use and modules_path.is_file() else []
    genome_of = gene_genomes(input_dir, gene_ids, modules_rows, spec_metadata,
                             gene_genome_map, genome_id, manifest=manifest)
    if use and not _specialisation_groups_match(input_dir, genome_of, spec_metadata, marker_sources):
        use, spec_metadata, modules_rows, marker_sources = False, {}, [], []
    genome_names = list(dict.fromkeys(genome_of.values()))
    if genomes:
        unknown = [name for name in genomes if name not in genome_names]
        if unknown:
            raise ValueError(f"unknown genome(s) {', '.join(unknown)}; the run has {', '.join(genome_names)}")
        genome_names = [name for name in genome_names if name in set(genomes)]
    selected = set(genome_names)

    module_records = {}
    if modules_cache and Path(modules_cache).is_file():
        try:
            module_records = json.loads(Path(modules_cache).read_text(encoding="utf-8"))["modules"]
        except (OSError, ValueError, KeyError, TypeError):
            module_records = {}
    diagrams = cache.get("module_diagrams", {})
    # KOs the viewer can show: those on a map or in a module definition.
    map_kos = {ko for record in cache["maps"].values() for entry in record["entries"] for ko in entry.get("kos", [])}
    map_kos |= {ko for record in module_records.values() for ko in KO_TOKEN.findall(record.get("definition", ""))}

    # Genome-level calls.
    accepted = {name: set() for name in genome_names}
    alternative = {name: set() for name in genome_names}
    gene_rows = {}
    for row in annotations:
        genome = genome_of[row["gene_id"]]
        if genome not in selected:
            continue
        calls = [ko for ko in _kos(row.get("accepted_ko")) if not _missing(row.get("accepted_ko"))]
        alternatives = _kos(row.get("alternative_kos"))
        accepted[genome].update(calls)
        alternative[genome].update(alternatives)
        gene_rows[row["gene_id"]] = (row, calls, alternatives)
    for name in genome_names:
        alternative[name] -= accepted[name]

    thresholds = {key: float(spec_metadata.get(key, value)) for key, value in DEFAULT_THRESHOLDS.items()}
    pathways = emerge_pathway_data(input_dir, use, spec_metadata, genome_names, accepted, thresholds,
                                   {gene: genome_of[gene] for gene in gene_rows}, marker_sources)
    rule_kos = {ko[:6] for rule in pathways["rules"].values()
                for text in [*rule["rx"].values(), rule["sig"]] for ko in re.findall(r"K\d{5,6}", text)}
    map_kos |= rule_kos

    # Per-gene evidence (map KOs for drill-down, plus all-gene tool calls and conflict evidence for diagnostics).
    evidence = defaultdict(list)
    tool_calls = defaultdict(lambda: defaultdict(set))
    conflict_ids = {gene_id for gene_id, (row, _, _) in gene_rows.items()
                    if (row.get("consensus_level") or "").strip() in ("conflict", "conflict_priority")}
    conflict_evidence = defaultdict(lambda: defaultdict(list))
    evidence_path = read_path(input_dir, "kolach_evidence.tsv")
    if evidence_path.is_file():
        for row in _rows(evidence_path, ["gene_id", *EVIDENCE_FIELDS, "supporting_methods"]):
            gene_id = row["gene_id"]
            if gene_id not in gene_rows:
                continue
            ko = row.get("ko") or ""
            if ko in map_kos:
                evidence[gene_id].append(
                    [None if _missing(row.get(name)) else row[name] for name in EVIDENCE_FIELDS])
            method = (row.get("method") or "").strip().lower()
            if method in DIAGNOSTIC_TOOLS and ko:
                orig = (row.get("original_status") or "").strip()
                if orig in PASSING_STATUSES:
                    tool_calls[gene_id][method].add(ko)
                if gene_id in conflict_ids:
                    score = row.get("deepkoala_probability") if method == "deepkoala" else row.get("bit_score")
                    conflict_evidence[gene_id][method].append([
                        ko,
                        None if _missing(score) else score,
                        None if _missing(row.get("e_value")) else row["e_value"],
                        orig,
                        "" if _missing(row.get("cross_method_status")) else row["cross_method_status"],
                    ])
    else:
        for gene_id, (row, _, _) in gene_rows.items():
            for tool in DIAGNOSTIC_TOOLS:
                raw = row.get(f"{tool}_ko")
                if not _missing(raw):
                    tool_calls[gene_id][tool].update(_kos(raw))

    diagnostics = diagnostics_data(gene_rows, genome_of, genome_names, tool_calls,
                                   {gid: dict(val) for gid, val in conflict_evidence.items()})
    compare = compare_data(compare_dir)
    report_metadata = metadata_for_report(genome_names, metadata) if metadata else None

    genes, ko_genes, weak = [], defaultdict(list), {name: set() for name in genome_names}
    genome_index = {name: index for index, name in enumerate(genome_names)}
    for gene_id, (row, calls, alternatives) in gene_rows.items():
        kos = set(calls) | set(alternatives) | {item[0] for item in evidence.get(gene_id, [])}
        kos &= map_kos
        if not kos:
            continue
        index = len(genes)
        genome = genome_of[gene_id]
        genes.append({
            "id": gene_id, "g": genome_index[genome], "a": calls, "x": alternatives,
            "c": row.get("consensus_level") or "", "d": "" if _missing(row.get("definition")) else row["definition"],
            "m": "" if _missing(row.get("evidence")) else row["evidence"], "e": evidence.get(gene_id, []),
        })
        for ko in sorted(kos):
            ko_genes[ko].append(index)
        weak[genome].update(ko for ko in kos if ko not in accepted[genome] and ko not in alternative[genome])

    # Maps: index stats for all, geometry only where some genome has a call.
    maps, used_kos = [], set()
    for map_id, record in cache["maps"].items():
        entry_kos = [entry["kos"] for entry in record["entries"] if entry.get("kos")]
        stats = {}
        for name in genome_names:
            statuses = [entry_status(kos, accepted[name], alternative[name]) for kos in entry_kos]
            stats[name] = [statuses.count(ACCEPTED), statuses.count(ALTERNATIVE), len(statuses)]
        item = {"id": map_id, "name": record.get("name", ""), "cat": record.get("category", ""),
                "sub": record.get("subcategory", ""), "kind": record.get("kind", "standard"),
                "modules": record.get("modules", []), "stats": stats,
                "kos": sorted({ko for kos in entry_kos for ko in kos})}
        if any(acc or alt for acc, alt, _ in stats.values()):
            item["nodes"], item["edges"], item["bounds"] = map_nodes(record, ko_info, compounds)
            # Both layouts draw protein/gene/compound relations only on maps without reactions.
            item["rel"] = [] if item["edges"] else [
                relation for relation in record.get("relations", []) if relation[2] not in ("maplink", "ECrel")]
            used_kos.update(item["kos"])
        maps.append(item)
    linked_maps = {item["id"] for item in maps}
    for item in maps:
        for node in item.get("nodes", []):
            if node.get("r") in linked_maps or node.get("t") != "m":
                continue
            node.pop("r", None)

    # Every KEGG module, with the maps that contain it and its diagram data.
    module_maps = defaultdict(list)
    for item in maps:
        for module in item["modules"]:
            module_maps[module].append(item["id"])
    module_defs = {}
    for module_id in sorted(set(module_records) | set(module_maps)):
        record = module_records.get(module_id, {})
        diagram = diagrams.get(module_id, {})
        module_defs[module_id] = {"name": record.get("name", ""), "cls": record.get("class", ""),
                                  "def": record.get("definition", ""), "maps": module_maps.get(module_id, []),
                                  "ort": diagram.get("orthology", []), "rx": diagram.get("reactions", []),
                                  "cpd": diagram.get("compounds", {})}
    module_calls = {name: {} for name in genome_names}
    for row in modules_rows:
        if not MODULE_ID.fullmatch(row.get("module_id") or ""):
            raise ValueError(f"invalid module_id {row.get('module_id')!r} in {modules_path}")
        if row.get("genome") in module_calls:
            module_calls[row["genome"]][row["module_id"]] = [row.get(name, "") for name in MODULE_FIELDS]
            module_defs.setdefault(row["module_id"], {"name": row.get("module_name", ""),
                                                      "cls": row.get("module_class", ""), "def": "",
                                                      "maps": [], "ort": [], "rx": [], "cpd": {}})
    used_kos |= {ko for record in module_defs.values() for ko in KO_TOKEN.findall(record["def"])}
    used_kos |= rule_kos

    # Genes the genome plot can mark: EMERGE pathway features, GraftM markers and CAZymes.
    cazy = cazy_data(input_dir, use, annotations, genome_of, genome_names)
    plotted = {gene for gene, (_, calls, _) in gene_rows.items() if set(calls) & rule_kos}
    plotted |= {row[0] for row in pathways["gm"]} | {row[0] for row in (cazy or {}).get("genes", [])}
    kos = {ko: [info["symbol"], info["name"], info["ec"]] for ko, info in sorted(ko_info.items())
           if ko in used_kos or ko in ko_genes}
    positions = {}
    input_type = manifest.get("input_type")
    if layout and (gffs or input_type != "protein"):
        source_names = None
        if input_type == "genome":
            source_names = {entry["genome"] for entry in manifest.get("inputs", [])} or None
        positions = genome_layout(input_dir, genome_of, genome_names, plotted, gffs, contigs,
                                  source_names=source_names)
    return {
        "meta": {
            "kolach_version": package_version(),
            "created": datetime.now(timezone.utc).replace(microsecond=0).isoformat(),
            "input_dir": str(input_dir.resolve()),
            "maps_source": cache.get("source", ""),
            "maps_missing": cache.get("missing", []),
            "thresholds": thresholds,
            "has_modules": bool(modules_rows),
            "has_evidence": evidence_path.is_file(),
            "evidence_fields": EVIDENCE_FIELDS,
            "module_fields": MODULE_FIELDS,
        },
        "genomes": genome_names,
        "calls": {name: {"a": sorted(accepted[name]), "x": sorted(alternative[name]), "w": sorted(weak[name])}
                  for name in genome_names},
        "maps": maps,
        "kos": kos,
        "genes": genes,
        "ko_genes": dict(sorted(ko_genes.items())),
        "modules": module_defs,
        "module_calls": module_calls,
        "pathways": pathways,
        "cazy": cazy,
        "layout": positions,
        "diagnostics": diagnostics,
        "compare": compare,
        "metadata": report_metadata,
    }


def render_report(data: dict, output) -> Path:
    """Write the viewer HTML with `data` embedded."""
    template = TEMPLATE.read_text(encoding="utf-8")
    if DATA_PLACEHOLDER not in template or DAGRE_PLACEHOLDER not in template:
        raise ValueError(f"{TEMPLATE} lacks a placeholder")
    dagre = DAGRE.read_text(encoding="utf-8")
    if "</script" in dagre.lower():
        raise ValueError(f"{DAGRE} cannot be inlined")
    payload = json.dumps(data, separators=(",", ":"), ensure_ascii=False, allow_nan=False)
    # Keep the JSON inert even when a field contains HTML script syntax.
    payload = payload.replace("<", "\\u003c")
    output = Path(output)
    output.parent.mkdir(parents=True, exist_ok=True)
    temporary = output.with_name(f".{output.name}.part")
    page = template.replace(DAGRE_PLACEHOLDER, dagre, 1).replace(DATA_PLACEHOLDER, payload, 1)
    temporary.write_text(page, encoding="utf-8")
    temporary.replace(output)
    return output


def build_report(input_dir, database_dir=None, output=None, *, genomes=None, maps_cache=None,
                 gene_genome_map=None, genome_id=None, specialisation=None, compare_dir=None,
                 metadata=None) -> Path:
    """Write `kolach_pathways.html` for a finished `kolach annotate` output directory."""
    input_dir = Path(input_dir).expanduser()
    database_dir = Path(database_dir).expanduser() if database_dir else None
    if maps_cache is None:
        if database_dir is None:
            raise ValueError("a database directory (or maps cache) is required for the KEGG maps")
        maps_cache = database_dir / MAPS_CACHE
    maps_cache = Path(maps_cache)
    if not maps_cache.is_file():
        raise FileNotFoundError(f"KEGG map cache {maps_cache} is missing; run `kolach download --refresh-kegg "
                                f"--database-dir {database_dir or maps_cache.parent}`")
    hierarchy = (database_dir or maps_cache.parent) / "ko00001.json"
    modules_cache = (database_dir or maps_cache.parent) / "kegg_modules.json"
    data = collect_report_data(input_dir, maps_cache, hierarchy_json=hierarchy, modules_cache=modules_cache,
                               genomes=genomes, gene_genome_map=gene_genome_map, genome_id=genome_id,
                               specialisation=specialisation, compare_dir=compare_dir, metadata=metadata)
    return render_report(data, Path(output) if output else output_path(input_dir, REPORT_FILE))


def build_genome_plot(input_dir, database_dir=None, output=None, *, genomes=None, gene_genome_map=None,
                      genome_id=None, gffs=None, contigs=None, specialisation=None, metadata=None) -> Path:
    """Write `kolach_genome_plot.html`: the circular genome plot of a finished annotate run.

    Contigs carry their genes' EMERGE function categories and CAZy substrates.
    Gene positions come from `gffs` (else the run's own Prodigal GFFs); contig
    FASTA files give exact lengths and the GC ring. `database_dir` (its
    ko00001.json) only adds gene symbols to the labels.
    """
    input_dir = Path(input_dir).expanduser()
    for path in [*(gffs or []), *(contigs or [])]:
        if not Path(path).is_file():
            raise FileNotFoundError(f"{path} not found")
    hierarchy = Path(database_dir).expanduser() / "ko00001.json" if database_dir else None
    if hierarchy is not None and not hierarchy.is_file():
        raise FileNotFoundError(f"{hierarchy} not found; run `kolach download` or omit --database-dir")
    data = collect_report_data(input_dir, None, hierarchy_json=hierarchy, genomes=genomes,
                               gene_genome_map=gene_genome_map, genome_id=genome_id, specialisation=specialisation,
                               layout=True, gffs=gffs, contigs=contigs, metadata=metadata)
    if not data["layout"]:
        raise ValueError("no gene positions: pass the genes' GFF with --gff (annotate --genome-fasta runs "
                         f"have {output_path(input_dir, PRODIGAL_GFF)}), and the contigs with --contigs")
    # The plot needs no KEGG map, module, diagnostics, compare or evidence data.
    data["meta"]["mode"] = "plot"
    data["modules"], data["module_calls"] = {}, {name: {} for name in data["genomes"]}
    data["diagnostics"], data["compare"] = None, None
    for gene in data["genes"]:
        gene["e"] = []
    return render_report(data, Path(output) if output else output_path(input_dir, GENOME_PLOT_FILE))
