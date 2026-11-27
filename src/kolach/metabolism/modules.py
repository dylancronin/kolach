"""Download KEGG reference modules and score their required steps.

KEGG module definitions use a compact Boolean notation:
- Top-level spaces and newlines separate sequential steps (AND).
- Inside parentheses, spaces denote conjunction (AND), equivalent to `+`.
- `+` joins required complex subunits (AND).
- `,` separates alternative enzymes or sub-routes (OR).
- `-` marks an optional subunit or optional step (excluded from requirements).
- `--` marks an undefined enzymatic step (excluded from requirements).

Each module is compiled into an AnnoGuild `PathwayRule` and scored with
`evaluate_pathway()` so KEGG modules share the same reaction-coverage (0.7) and
KO-coverage (0.6) thresholds as `kolach`'s curated specialisation pathways.
"""

from dataclasses import dataclass
import hashlib
import http.client
import json
import os
from pathlib import Path
import re
import tempfile
import time
from urllib.error import HTTPError, URLError
from urllib.request import Request, urlopen
import warnings

from kolach import package_version
from kolach.metabolism.evaluate import (
    Expression,
    PathwayRule,
    evaluate_pathway,
    expression_tokens,
    signature_present,
)
from kolach.tables import write_records


MODULES_CACHE = "kegg_modules.json"
MODULES_TABLE = "kolach_kegg_modules.tsv"
MODULES_MATRIX = "kolach_kegg_module_matrix.tsv"
MODULE_COLUMNS = [
    "genome",
    "module_id",
    "module_name",
    "module_class",
    "is_signature",
    "called",
    "reaction_coverage",
    "ko_coverage",
    "strict_step_completeness",
    "steps_needed",
    "supporting_features",
    "missing_features",
]

KEGG_REST = "https://rest.kegg.jp"
KEGG_BATCH_SIZE = 10
KEGG_RATE_LIMIT_SECONDS = 0.35
KEGG_FETCH_RETRIES = 3
KEGG_RETRY_STATUS_CODES = frozenset({429, 500, 502, 503, 504})

MODULE_ID = re.compile(r"M[0-9]{5}")
FEATURE_ID = re.compile(r"[KM][0-9]{5}")
DEFINITION_TOKEN = re.compile(r"[KM][0-9]{5}|--|\s+|\S")
FLAT_FILE_FIELDS = frozenset({"ENTRY", "NAME", "CLASS", "DEFINITION"})


# ---------------------------------------------------------------------------
# Data model
# ---------------------------------------------------------------------------

@dataclass(frozen=True)
class KeggModule:
    """Compiled KEGG module definition and precomputed token metadata."""

    name: str
    module_class: str
    rule: PathwayRule
    dependencies: frozenset[str]
    all_tokens: frozenset[str] = frozenset()
    all_tokens_text: str = ""

    @property
    def is_signature(self) -> bool:
        return self.module_class.split(";", 1)[0].strip() == "Signature modules"


# ---------------------------------------------------------------------------
# KEGG definition parser
# ---------------------------------------------------------------------------

def _definition_steps(definition: str):
    """Split a KEGG DEFINITION string into token lists, one per top-level step.

    Formatting whitespace around explicit `+` / `,` operators and just inside
    parentheses is removed. Remaining spaces separate steps at depth 0 and act
    as `+` (AND) inside parentheses. Spaces before `-` are preserved at depth 0
    so `K00001 -K00002` stays two steps (one required, one optional).
    """
    normalized = re.sub(r"\s*([+,])\s*", r"\1", definition)
    normalized = re.sub(r"\(\s+|\s+\)", lambda match: match[0].strip(), normalized)

    depth = 0
    current_step: list[str] = []
    for token in DEFINITION_TOKEN.findall(normalized):
        if token == "(":
            depth += 1
        elif token == ")":
            depth -= 1
            if depth < 0:
                raise ValueError("unbalanced parentheses")

        if token.isspace() and depth == 0:
            if current_step:
                yield current_step
                current_step = []
        else:
            current_step.append("+" if token.isspace() else token)

    if depth != 0:
        raise ValueError("unbalanced parentheses")
    if current_step:
        yield current_step


def _combine_required(kind: str, children: list[Expression | None]) -> Expression | None:
    """Drop optional/undefined (`None`) children and build an AND/OR node if >1 remain."""
    required = tuple(child for child in children if child is not None)
    if not required:
        return None
    if len(required) == 1:
        return required[0]
    return Expression(kind, children=required)


def _step_expression(tokens: list[str]) -> Expression | None:
    """Parse one top-level KEGG step into an `Expression`, or `None` if optional/empty."""
    position = 0

    def peek() -> str:
        return tokens[position] if position < len(tokens) else ""

    def take() -> str:
        nonlocal position
        token = peek()
        position += 1
        return token

    def parse_atom() -> Expression | None:
        token = take()
        if token == "(":
            node = parse_alternatives()
            if take() != ")":
                raise ValueError("expected closing parenthesis")
            return node
        if token == "--":
            return None
        if FEATURE_ID.fullmatch(token):
            return Expression("token", token)
        raise ValueError(f"expected a KO or module identifier, got {token!r}")

    def parse_component() -> Expression | None:
        if peek() == "-":
            take()
            # Validate syntax of the optional component before discarding it.
            parse_atom()
            return None
        return parse_atom()

    def parse_complex() -> Expression | None:
        components = [parse_component()]
        while peek() in ("+", "-"):
            if peek() == "+":
                take()
            # A bare '-' is consumed inside parse_component() and yields None.
            components.append(parse_component())
        return _combine_required("and", components)

    def parse_alternatives() -> Expression | None:
        alternatives = [parse_complex()]
        while peek() == ",":
            take()
            alternatives.append(parse_complex())
        return _combine_required("or", alternatives)

    expression = parse_alternatives()
    if peek():
        raise ValueError(f"unexpected token {peek()!r}")
    return expression


def parse_kegg_module(module_id: str, definition: str) -> PathwayRule:
    """Convert a KEGG module DEFINITION string into an AnnoGuild `PathwayRule`.

    Repeated steps are retained with distinct reaction IDs (`1..N`) so they
    contribute independently to reaction and KO coverage, matching AnnoGuild.
    """
    try:
        steps = []
        for tokens in _definition_steps(definition):
            step = _step_expression(tokens)
            if step is not None:
                steps.append(step)
        if not steps:
            raise ValueError("definition has no required steps")
    except ValueError as error:
        raise ValueError(f"KEGG module {module_id}: {error} in {definition!r}") from error

    reactions = {str(index): step for index, step in enumerate(steps, start=1)}
    route = tuple(reactions)
    return PathwayRule(module_id, reactions, (route,), None)


# ---------------------------------------------------------------------------
# Cache loading and KEGG REST download
# ---------------------------------------------------------------------------

def load_kegg_modules(path) -> tuple[dict[str, KeggModule], str]:
    """Load and compile cached KEGG module definitions, returning `(modules, sha256)`."""
    path = Path(path)
    payload = path.read_bytes()
    try:
        records = json.loads(payload)["modules"]
        if not isinstance(records, dict) or not records:
            raise ValueError("expected a nonempty modules object")

        modules: dict[str, KeggModule] = {}
        for module_id, record in sorted(records.items()):
            if not MODULE_ID.fullmatch(module_id):
                raise ValueError(f"invalid module ID {module_id!r}")
            if not isinstance(record, dict) or any(
                not isinstance(record.get(field), str) or not record[field].strip()
                for field in ("name", "class", "definition")
            ):
                raise ValueError(f"KEGG module {module_id} needs a name, class, and definition")

            rule = parse_kegg_module(module_id, record["definition"])
            all_tokens = frozenset().union(*(expression_tokens(expr) for expr in rule.reactions.values()))
            dependencies = frozenset(token for token in all_tokens if MODULE_ID.fullmatch(token))
            modules[module_id] = KeggModule(
                name=record["name"],
                module_class=record["class"],
                rule=rule,
                dependencies=dependencies,
                all_tokens=all_tokens,
                all_tokens_text=";".join(sorted(all_tokens)),
            )
    except (ValueError, TypeError, KeyError) as error:
        raise ValueError(f"Invalid KEGG module cache {path}: {error}") from error
    return modules, hashlib.sha256(payload).hexdigest()


def is_valid_modules_json(path) -> bool:
    """Return True if `path` exists and compiles cleanly as a KEGG module cache."""
    try:
        load_kegg_modules(path)
    except (OSError, ValueError):
        return False
    return True


def _fetch(endpoint: str) -> str:
    """Fetch a UTF-8 text endpoint from KEGG REST with retries on transient errors."""
    request = Request(f"{KEGG_REST}/{endpoint}", headers={"User-Agent": f"kolach/{package_version()}"})
    for attempt in range(1, KEGG_FETCH_RETRIES + 1):
        try:
            with urlopen(request, timeout=60) as response:
                return response.read().decode("utf-8")
        except HTTPError as error:
            if error.code not in KEGG_RETRY_STATUS_CODES or attempt == KEGG_FETCH_RETRIES:
                raise
        except (URLError, TimeoutError, ConnectionError, http.client.HTTPException):
            # Includes connections dropped mid-response (IncompleteRead, RemoteDisconnected).
            if attempt == KEGG_FETCH_RETRIES:
                raise
        time.sleep(attempt)
    raise AssertionError("unreachable")


def _read_batch(text: str, requested: list[str]) -> dict[str, dict[str, str]]:
    """Parse a KEGG flat-file `get/M...` response and verify every requested ID arrived."""
    requested_set = set(requested)
    records: dict[str, dict[str, str]] = {}
    fields: dict[str, str] = {}
    current_field = ""

    # KEGG flat-file field tags occupy columns 0..11; values start at column 12.
    for line in text.strip("\n\r").splitlines():
        if line == "///":
            module_id = fields.get("ENTRY", "").partition(" ")[0]
            if module_id not in requested_set or module_id in records:
                raise ValueError(f"Unexpected or duplicate KEGG module entry {module_id!r}")
            records[module_id] = {
                "name": fields.get("NAME", "").replace("\n", " "),
                "class": fields.get("CLASS", "").replace("\n", " "),
                "definition": fields.get("DEFINITION", ""),
            }
            fields = {}
            current_field = ""
            continue

        tag, value = line[:12].strip(), line[12:].strip()
        if tag:
            current_field = tag
        if current_field in FLAT_FILE_FIELDS:
            if tag:
                if current_field in fields:
                    entry_label = fields.get("ENTRY", requested)
                    raise ValueError(f"Duplicate KEGG flat-file field {current_field} for {entry_label}")
                fields[current_field] = value
            elif value:
                fields[current_field] += "\n" + value

    if fields or requested_set != records.keys():
        missing = sorted(requested_set - records.keys())
        raise ValueError(f"Incomplete KEGG module batch; missing entries: {', '.join(missing) or 'none'}")
    return records


def _parse_module_inventory(listing: str) -> list[str]:
    """Extract and validate module IDs from `rest.kegg.jp/list/module`."""
    identifiers: list[str] = []
    for line in listing.splitlines():
        if not line.strip():
            continue
        identifier, tab, name = line.partition("\t")
        identifier = identifier.removeprefix("md:")
        if not MODULE_ID.fullmatch(identifier) or not tab or not name.strip():
            raise ValueError(f"Invalid KEGG module inventory row: {line!r}")
        identifiers.append(identifier)

    if not identifiers or len(identifiers) != len(set(identifiers)):
        raise ValueError("KEGG module inventory is empty or contains duplicate IDs")
    return identifiers


def download_kegg_modules(database_dir, force_download=False, verbose=True) -> Path:
    """Download and atomically cache all KEGG reference module definitions."""
    path = Path(database_dir).expanduser().resolve() / MODULES_CACHE
    if not force_download and is_valid_modules_json(path):
        return path

    path.parent.mkdir(parents=True, exist_ok=True)
    if verbose:
        print(f"[kolach] Downloading KEGG modules to {path}...")

    identifiers = _parse_module_inventory(_fetch("list/module"))
    records: dict[str, dict[str, str]] = {}
    for offset in range(0, len(identifiers), KEGG_BATCH_SIZE):
        batch = identifiers[offset:offset + KEGG_BATCH_SIZE]
        time.sleep(KEGG_RATE_LIMIT_SECONDS)
        records.update(_read_batch(_fetch("get/" + "+".join(batch)), batch))

    fd, temp_name = tempfile.mkstemp(prefix=f".{path.name}.", suffix=".part", dir=path.parent)
    temporary = Path(temp_name)
    try:
        with os.fdopen(fd, "w", encoding="utf-8") as handle:
            json.dump({"modules": records}, handle, sort_keys=True, indent=2, ensure_ascii=False)
            handle.write("\n")
        # Validate every downloaded definition before replacing any existing cache.
        load_kegg_modules(temporary)
        # mkstemp creates the file 0600; give it normal umask permissions so a
        # shared database directory stays readable by the group.
        umask = os.umask(0)
        os.umask(umask)
        os.chmod(temporary, 0o666 & ~umask)
        temporary.replace(path)
    finally:
        temporary.unlink(missing_ok=True)

    if verbose:
        print(f"[kolach] Downloaded {len(records):,} KEGG modules.")
    return path


# ---------------------------------------------------------------------------
# Evaluation and report writing
# ---------------------------------------------------------------------------

def _modules_in_dependency_order(modules: dict[str, KeggModule], include_signature: bool) -> dict[str, KeggModule]:
    """Topologically order selected modules so referenced M-numbers are evaluated first."""
    remaining = {
        module_id: module
        for module_id, module in sorted(modules.items())
        if include_signature or not module.is_signature
    }
    resolved: dict[str, KeggModule] = {}
    while remaining:
        ready = [module_id for module_id, module in remaining.items() if module.dependencies <= resolved.keys()]
        if not ready:
            warnings.warn(
                "Skipping KEGG modules with missing or cyclic dependencies: " + ", ".join(remaining),
                stacklevel=3,
            )
            break
        for module_id in ready:
            resolved[module_id] = remaining.pop(module_id)
    return resolved


def _evaluate_single_module(
    genome: str,
    module_id: str,
    module: KeggModule,
    features: set[str],
    reaction_threshold: float,
    ko_threshold: float,
) -> dict:
    """Score one `(genome, module)` pair using pathway coverage and strict step completeness."""
    steps_needed = len(module.rule.reactions)

    # Fast path: when a genome carries none of the module's KOs/dependencies,
    # all coverages are zero and every required feature is missing.
    if module.all_tokens and features.isdisjoint(module.all_tokens):
        return {
            "genome": genome,
            "module_id": module_id,
            "module_name": module.name,
            "module_class": module.module_class,
            "is_signature": module.is_signature,
            "called": False,
            "reaction_coverage": 0.0,
            "ko_coverage": 0.0,
            "strict_step_completeness": 0.0,
            "steps_needed": steps_needed,
            "supporting_features": "",
            "missing_features": module.all_tokens_text,
        }

    result = evaluate_pathway(module.rule, features, reaction_threshold, ko_threshold)
    complete_steps = sum(signature_present(step, features) for step in module.rule.reactions.values())
    return {
        "genome": genome,
        "module_id": module_id,
        "module_name": module.name,
        "module_class": module.module_class,
        "is_signature": module.is_signature,
        "called": result["called"],
        "reaction_coverage": result["reaction_coverage"],
        "ko_coverage": result["ko_coverage"],
        "strict_step_completeness": complete_steps / steps_needed,
        "steps_needed": steps_needed,
        "supporting_features": result["supporting_features"],
        "missing_features": result["missing_features"],
    }


def evaluate_kegg_modules(
    modules: dict[str, KeggModule],
    genome_kos: dict[str, set[str]],
    *,
    reaction_threshold=0.7,
    ko_threshold=0.6,
    include_signature=False,
) -> list[dict]:
    """Evaluate each selected KEGG module per genome in dependency order."""
    ordered = _modules_in_dependency_order(modules, include_signature)
    output_order = sorted(ordered)
    rows: list[dict] = []

    for genome, kos in sorted(genome_kos.items()):
        features = kos.copy()
        genome_rows: dict[str, dict] = {}
        for module_id, module in ordered.items():
            row = _evaluate_single_module(genome, module_id, module, features, reaction_threshold, ko_threshold)
            genome_rows[module_id] = row
            if row["called"]:
                # Later signature modules can reference this call via its M-number.
                features.add(module_id)
        rows.extend(genome_rows[module_id] for module_id in output_order)
    return rows


def write_module_reports(output_dir: Path, rows: list[dict], genomes, write_matrices: bool) -> dict[str, Path]:
    """Write `kolach_kegg_modules.tsv` and, optionally, the wide Boolean matrix."""
    paths = {"kegg_modules": output_dir / MODULES_TABLE}
    write_records(rows, paths["kegg_modules"], MODULE_COLUMNS)

    if write_matrices:
        paths["kegg_module_matrix"] = output_dir / MODULES_MATRIX
        module_ids = sorted({row["module_id"] for row in rows})
        calls = {genome: {"genome": genome} for genome in sorted(genomes)}
        for row in rows:
            calls[row["genome"]][row["module_id"]] = row["called"]
        write_records(list(calls.values()), paths["kegg_module_matrix"], ["genome", *module_ids])
    return paths
