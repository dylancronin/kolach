"""Download and parse KEGG reference pathway maps (KGML) for the pathway viewer.

Each KEGG map is cached as the node geometry of its KO-level KGML file
(`rest.kegg.jp/get/koNNNNN/kgml`): ortholog boxes (or reaction lines on global
and overview maps), compound circles, links to other maps, and the reactions
joining compounds through orthologs. Map names and classes come from
ko00001.json, and `link/pathway/module` records which KEGG modules belong to
each map. Everything goes into one JSON cache, `kegg_maps.json`, next to the
other KEGG files in the database directory.

No KEGG map images are downloaded or redistributed: `kolach report` draws the
maps itself from this geometry.
"""

from collections.abc import Iterable, Mapping
import json
import os
from pathlib import Path
import re
import tempfile
import time
from urllib.error import HTTPError
import xml.etree.ElementTree as ET

from kolach.utils.logging import get_logger
from kolach.utils.download import set_default_permissions

logger = get_logger(__name__)

MAPS_CACHE = "kegg_maps.json"
# 2: KGML relations and KEGG module diagram data.
CACHE_VERSION = 2
MAP_ID = re.compile(r"ko\d{5}")
KO_ID = re.compile(r"K\d{5}")
PATH_TAG = re.compile(r"\s*\[PATH:(ko\d{5})\]")
# anvi'o's GLOBAL_MAP_ID_PATTERN / OVERVIEW_MAP_ID_PATTERN: KOs are reaction lines there, not boxes.
GLOBAL_MAP = re.compile(r"ko011\d\d")
OVERVIEW_MAP = re.compile(r"ko012\d\d")
# Compound-like KGML identifiers whose names `list/<database>` provides.
NAME_DATABASES = {"cpd": "compound", "gl": "glycan", "dr": "drug"}
# KEGG REST `get` accepts at most 10 entries per request.
MODULE_BATCH = 10


def map_kind(map_id: str) -> str:
    """'global', 'overview' or 'standard' (how KEGG draws a map's KOs)."""
    if GLOBAL_MAP.fullmatch(map_id):
        return "global"
    if OVERVIEW_MAP.fullmatch(map_id):
        return "overview"
    return "standard"


# ---------------------------------------------------------------------------
# KGML
# ---------------------------------------------------------------------------

def _number(value):
    """A KGML coordinate as an int when integral (keeps the JSON cache small)."""
    number = float(value)
    return int(number) if number.is_integer() else number


def _graphics(element) -> dict:
    graphic = {"shape": element.get("type", "rectangle")}
    label = element.get("name")
    if label:
        graphic["label"] = label
    coords = element.get("coords")
    if coords:
        graphic["coords"] = [_number(value) for value in coords.split(",") if value.strip()]
    for attribute, key in (("x", "x"), ("y", "y"), ("width", "w"), ("height", "h")):
        value = element.get(attribute)
        if value not in (None, ""):
            graphic[key] = _number(value)
    for attribute in ("fgcolor", "bgcolor"):
        value = element.get(attribute)
        if value:
            graphic[attribute] = value
    return graphic


def parse_kgml(text) -> dict:
    """Parse one KGML document into the cached map record.

    Returns `{"number", "title", "entries", "reactions", "relations"}`. Each
    entry keeps its KGML id, type, KEGG identifiers (`names`), the KOs among
    them, and every `<graphics>` element. Reactions are `{entry, name,
    reversible, substrates, products}`, with substrates and products as entry
    ids. Relations (protein-protein, gene expression, protein-compound, enzyme
    and map links) are `[entry1, entry2, type, [[subtype, value], ...]]`.
    """
    root = ET.fromstring(text.encode("utf-8") if isinstance(text, str) else text)
    if root.tag != "pathway":
        raise ValueError(f"expected a KGML <pathway> root, found <{root.tag}>")
    entries = []
    for element in root.iterfind("entry"):
        names = (element.get("name") or "").split()
        entry = {
            "id": int(element.get("id")),
            "type": element.get("type", ""),
            "names": names,
            "graphics": [_graphics(graphic) for graphic in element.iterfind("graphics")],
        }
        kos = [name[3:] for name in names if name.startswith("ko:") and KO_ID.fullmatch(name[3:])]
        if kos:
            entry["kos"] = kos
        if element.get("reaction"):
            entry["reaction"] = element.get("reaction")
        components = [int(component.get("id")) for component in element.iterfind("component")]
        if components:
            entry["components"] = components
        entries.append(entry)

    # A KGML reaction's id is the id of the ortholog entry that catalyses it.
    reactions = []
    for element in root.iterfind("reaction"):
        reactions.append({
            "entry": int(element.get("id")),
            "name": element.get("name", ""),
            "reversible": element.get("type") == "reversible",
            "substrates": [int(item.get("id")) for item in element.iterfind("substrate")],
            "products": [int(item.get("id")) for item in element.iterfind("product")],
        })
    relations = []
    for element in root.iterfind("relation"):
        relations.append([int(element.get("entry1")), int(element.get("entry2")), element.get("type", ""),
                          [[item.get("name", ""), item.get("value", "")] for item in element.iterfind("subtype")]])
    return {
        "number": root.get("number", ""),
        "title": root.get("title", ""),
        "entries": entries,
        "reactions": reactions,
        "relations": relations,
    }


# ---------------------------------------------------------------------------
# KEGG hierarchy and REST listings
# ---------------------------------------------------------------------------

def hierarchy_maps(hierarchy_json) -> dict[str, dict[str, str]]:
    """KEGG maps named in ko00001.json, in hierarchy order: {koNNNNN: {name, category, subcategory}}."""
    with open(hierarchy_json, encoding="utf-8") as handle:
        data = json.load(handle)
    maps: dict[str, dict[str, str]] = {}
    for level_a in data.get("children", []):
        for level_b in level_a.get("children", []):
            for level_c in level_b.get("children", []):
                name = level_c.get("name", "").strip()
                match = PATH_TAG.search(name)
                if not match or match[1] in maps:
                    continue
                maps[match[1]] = {
                    # "00010 Glycolysis / Gluconeogenesis [PATH:ko00010]" -> "Glycolysis / Gluconeogenesis"
                    "name": re.sub(r"^\d{5}\s+", "", PATH_TAG.sub("", name)).strip(),
                    "category": level_a.get("name", "").strip(),
                    "subcategory": level_b.get("name", "").strip(),
                }
    return maps


def hierarchy_kos(hierarchy_json) -> dict[str, dict[str, str]]:
    """KO symbol, name and EC numbers from ko00001.json: {K00001: {symbol, name, ec}}."""
    with open(hierarchy_json, encoding="utf-8") as handle:
        data = json.load(handle)
    kos: dict[str, dict[str, str]] = {}
    stack = list(data.get("children", []))
    while stack:
        node = stack.pop()
        stack.extend(node.get("children", []))
        parts = node.get("name", "").strip().split(None, 1)
        if not parts or not KO_ID.fullmatch(parts[0]) or parts[0] in kos:
            continue
        text = parts[1] if len(parts) > 1 else ""
        ec = re.search(r"\[EC:([^\]]+)\]", text)
        description = re.sub(r"\s*\[EC:[^\]]+\]", "", text).strip()
        symbol, _, name = description.partition("; ")
        if not name:
            symbol, name = "", description
        kos[parts[0]] = {"symbol": symbol.strip(), "name": name.strip(), "ec": ec[1].strip() if ec else ""}
    return kos


def parse_module_links(listing: str) -> dict[str, list[str]]:
    """`link/pathway/module` rows (md:M00001<TAB>path:map00010) as {ko00010: [M00001, ...]}."""
    links: dict[str, set[str]] = {}
    for line in listing.splitlines():
        if not line.strip():
            continue
        module, _, pathway = line.partition("\t")
        module, pathway = module.strip().removeprefix("md:"), pathway.strip().removeprefix("path:")
        if not re.fullmatch(r"M\d{5}", module) or not re.fullmatch(r"(map|ko)\d{5}", pathway):
            raise ValueError(f"invalid KEGG module-pathway link row: {line!r}")
        links.setdefault("ko" + pathway[-5:], set()).add(module)
    return {map_id: sorted(modules) for map_id, modules in sorted(links.items())}


MODULE_FIELDS = ("ENTRY", "NAME", "DEFINITION", "ORTHOLOGY", "REACTION", "COMPOUND")


def parse_module_flat_files(text: str) -> dict[str, dict]:
    """Module diagram data from KEGG `get/M...` flat files.

    Per module: `orthology` [[KO list text, description]], `reactions`
    [[[R ids], [substrate C ids], [product C ids]]] and `compounds` {C id: name}.
    ORTHOLOGY lines name the KOs of each step with its [RN:...] reactions, and
    REACTION lines give each reaction's compounds, which lets the viewer draw a
    module as compounds joined by its steps.
    """
    modules: dict[str, dict] = {}
    fields: dict[str, list[str]] = {}
    current = ""
    for line in text.splitlines():
        if line.startswith("///"):
            module_id = " ".join(fields.get("ENTRY", [""])).split()[0] if fields.get("ENTRY") else ""
            if re.fullmatch(r"M\d{5}", module_id):
                modules[module_id] = _module_record(fields)
            fields, current = {}, ""
            continue
        tag, value = line[:12].strip(), line[12:].strip()
        if tag:
            current = tag
        if current in MODULE_FIELDS and value:
            fields.setdefault(current, []).append(value)
    return modules


def _compound_side(text: str) -> list[str]:
    return re.findall(r"\b[CGD]\d{5}\b", text)


def _split_first(line: str) -> tuple[str, str]:
    """A flat-file value's leading identifier list and the rest (KEGG uses one or more spaces)."""
    first, _, rest = line.strip().partition(" ")
    return first, rest.strip()


def _module_record(fields: dict[str, list[str]]) -> dict:
    orthology = []
    for line in fields.get("ORTHOLOGY", []):
        kos, description = _split_first(line)
        orthology.append([kos, description])
    reactions = []
    for line in fields.get("REACTION", []):
        ids, equation = _split_first(line)
        lhs, rhs = (re.split(r"\s*(?:<=>|<->|->|=>)\s*", equation.strip(), maxsplit=1) + [""])[:2]
        reactions.append([re.findall(r"R\d{5}", ids), _compound_side(lhs), _compound_side(rhs)])
    compounds = {}
    for line in fields.get("COMPOUND", []):
        identifier, name = _split_first(line)
        if re.fullmatch(r"[CGD]\d{5}", identifier):
            compounds[identifier] = name
    return {"orthology": orthology, "reactions": reactions, "compounds": compounds}


def parse_name_listing(listing: str, prefix: str) -> dict[str, str]:
    """`list/compound`-style rows as {cpd:C00001: first name}."""
    names = {}
    for line in listing.splitlines():
        identifier, tab, text = line.partition("\t")
        if not tab:
            continue
        identifier = identifier.strip()
        if ":" not in identifier:
            identifier = f"{prefix}:{identifier}"
        names[identifier] = text.split(";", 1)[0].strip()
    return names


# ---------------------------------------------------------------------------
# Cache
# ---------------------------------------------------------------------------

def parse_map_listing(listing: str) -> dict[str, str]:
    """`list/pathway/ko` rows (ko00010<TAB>Glycolysis / Gluconeogenesis) as {ko00010: name}."""
    names = {}
    for line in listing.splitlines():
        identifier, tab, name = line.partition("\t")
        identifier = identifier.strip().removeprefix("path:")
        if not line.strip():
            continue
        if not tab or not MAP_ID.fullmatch(identifier):
            raise ValueError(f"invalid KEGG pathway listing row: {line!r}")
        names[identifier] = name.strip()
    return names


def build_maps_cache(kgml: Mapping[str, str], hierarchy_json, *, map_names=None, map_modules=None,
                     compound_names=None, missing: Iterable[str] = (), source: str = "",
                     module_diagrams=None) -> dict:
    """Assemble the cache from KGML text per map id (koNNNNN) and the KEGG hierarchy.

    ko00001 does not list the global and overview maps (011xx/012xx), so their
    names come from `map_names` (or the KGML title) and they are classed as
    KEGG's "Global and overview maps".
    """
    catalogue = hierarchy_maps(hierarchy_json)
    maps = {}
    for map_id, text in kgml.items():
        if not MAP_ID.fullmatch(map_id):
            raise ValueError(f"invalid KEGG map id {map_id!r}")
        try:
            record = parse_kgml(text)
        except (ET.ParseError, ValueError, TypeError) as error:
            raise ValueError(f"invalid KGML for {map_id}: {error}") from error
        kind = map_kind(map_id)
        info = catalogue.get(map_id) or {
            "category": "09100 Metabolism" if kind != "standard" else "",
            "subcategory": "09101 Global and overview maps" if kind != "standard" else ""}
        record.update(name=info.get("name") or (map_names or {}).get(map_id) or record["title"],
                      category=info["category"], subcategory=info["subcategory"], kind=kind,
                      modules=list((map_modules or {}).get(map_id, [])))
        maps[map_id] = record
    used = {name for record in maps.values() for entry in record["entries"] if entry["type"] != "ortholog"
            for name in entry["names"]}
    return {
        "version": CACHE_VERSION,
        "source": source,
        "maps": maps,
        # Maps in ko00001 without a KO KGML file (listed so the viewer can say so).
        "missing": sorted(set(missing)),
        "compounds": {name: text for name, text in sorted((compound_names or {}).items()) if name in used},
        # Per KEGG module: ORTHOLOGY, REACTION and COMPOUND lines for module diagrams.
        "module_diagrams": dict(sorted((module_diagrams or {}).items())),
    }


def write_maps_cache(cache: dict, path) -> Path:
    """Atomically write a validated cache."""
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    fd, temp_name = tempfile.mkstemp(prefix=f".{path.name}.", suffix=".part", dir=path.parent)
    temporary = Path(temp_name)
    try:
        with os.fdopen(fd, "w", encoding="utf-8") as handle:
            json.dump(cache, handle, separators=(",", ":"), ensure_ascii=False)
            handle.write("\n")
        load_kegg_maps(temporary)
        set_default_permissions(temporary)
        temporary.replace(path)
    finally:
        temporary.unlink(missing_ok=True)
    return path


def load_kegg_maps(path) -> dict:
    """Load and sanity-check a `kegg_maps.json` cache."""
    path = Path(path)
    try:
        with open(path, encoding="utf-8") as handle:
            cache = json.load(handle)
        if cache.get("version") != CACHE_VERSION:
            raise ValueError(f"cache version {cache.get('version')!r}, expected {CACHE_VERSION}; refresh it with "
                             "`kolach download --refresh-kegg`")
        maps = cache.get("maps")
        if not isinstance(maps, dict) or not maps:
            raise ValueError("expected a nonempty maps object")
        for map_id, record in maps.items():
            if not MAP_ID.fullmatch(map_id) or not isinstance(record.get("entries"), list):
                raise ValueError(f"invalid map record {map_id!r}")
    except (json.JSONDecodeError, AttributeError, TypeError) as error:
        raise ValueError(f"Invalid KEGG map cache {path}: {error}") from error
    except ValueError as error:
        raise ValueError(f"Invalid KEGG map cache {path}: {error}") from error
    return cache


def is_valid_maps_json(path) -> bool:
    try:
        load_kegg_maps(path)
    except (OSError, ValueError):
        return False
    return True


def kgml_directory_texts(kgml_dir, map_ids: Iterable[str]) -> tuple[dict[str, str], list[str]]:
    """KGML text of each map from a local directory of koNNNNN.xml files (e.g. anvi'o's KEGG snapshot)."""
    kgml_dir = Path(kgml_dir)
    texts, missing = {}, []
    for map_id in map_ids:
        path = kgml_dir / f"{map_id}.xml"
        if path.is_file():
            texts[map_id] = path.read_text(encoding="utf-8")
        else:
            missing.append(map_id)
    return texts, missing


def download_kegg_maps(database_dir, force_download=False, verbose=True, kgml_dir=None) -> Path:
    """Download every KEGG map's KO KGML into `{database_dir}/kegg_maps.json`.

    With `kgml_dir`, KGML files are read from that directory (koNNNNN.xml)
    instead of KEGG REST, so a validation can use the exact KGML another tool
    draws from; the map list, module links and compound names are still
    fetched from KEGG REST.
    """
    from kolach.metabolism.modules import KEGG_RATE_LIMIT_SECONDS, _fetch
    from kolach.kegg.pathways import download_kegg_hierarchy

    database_dir = Path(database_dir).expanduser().resolve()
    path = database_dir / MAPS_CACHE
    if not force_download and kgml_dir is None and is_valid_maps_json(path):
        return path
    hierarchy = download_kegg_hierarchy(database_dir, verbose=verbose)
    map_ids = list(hierarchy_maps(hierarchy))
    time.sleep(KEGG_RATE_LIMIT_SECONDS)
    map_names = parse_map_listing(_fetch("list/pathway/ko"))
    known = set(map_ids)
    map_ids += [map_id for map_id in map_names if map_id not in known]

    if kgml_dir is not None:
        # Maps of that snapshot that today's KEGG lists elsewhere still count.
        local = sorted(path.stem for path in Path(kgml_dir).glob("ko[0-9][0-9][0-9][0-9][0-9].xml"))
        known = set(map_ids)
        map_ids += [map_id for map_id in local if map_id not in known]
        texts, missing = kgml_directory_texts(kgml_dir, map_ids)
        source = f"kgml_dir:{Path(kgml_dir).resolve()}"
    else:
        if verbose:
            logger.info(f"Downloading {len(map_ids):,} KEGG map KGML files to {path}...")
        texts, missing = {}, []
        for map_id in map_ids:
            time.sleep(KEGG_RATE_LIMIT_SECONDS)
            try:
                text = _fetch(f"get/{map_id}/kgml")
            except HTTPError as error:
                if error.code != 404:
                    raise
                text = ""
            if text.strip():
                texts[map_id] = text
            else:
                missing.append(map_id)
        source = "rest.kegg.jp"

    time.sleep(KEGG_RATE_LIMIT_SECONDS)
    map_modules = parse_module_links(_fetch("link/pathway/module"))
    compound_names = {}
    for prefix, database in NAME_DATABASES.items():
        time.sleep(KEGG_RATE_LIMIT_SECONDS)
        compound_names.update(parse_name_listing(_fetch(f"list/{database}"), prefix))
    module_ids = sorted({module for modules in map_modules.values() for module in modules})
    time.sleep(KEGG_RATE_LIMIT_SECONDS)
    module_ids = sorted(set(module_ids) | set(re.findall(r"M\d{5}", _fetch("list/module"))))
    module_diagrams = {}
    for offset in range(0, len(module_ids), MODULE_BATCH):
        time.sleep(KEGG_RATE_LIMIT_SECONDS)
        module_diagrams.update(parse_module_flat_files(_fetch("get/" + "+".join(module_ids[offset:offset + MODULE_BATCH]))))

    cache = build_maps_cache(texts, hierarchy, map_names=map_names, map_modules=map_modules,
                             compound_names=compound_names, missing=missing, source=source,
                             module_diagrams=module_diagrams)
    write_maps_cache(cache, path)
    if verbose:
        logger.info(f"Cached {len(texts):,} KEGG maps ({len(missing):,} without KO KGML).")
    return path
