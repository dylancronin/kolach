"""Aggregate accepted KOs, evaluate pathways, and write legacy-format guilds.

The four-column specialisation table and wide Boolean product match AnnoGuild.
Unassessed evidence and pathway explanations live in separate reports so existing
analysis scripts can continue to read the original schemas.
"""

import hashlib
import json
import math
from pathlib import Path
import re
import warnings

import polars as pl

from kolach.methods.graftm import MARKER_FEATURES, PLACEMENTS_FILE
from kolach.run.layout import ANNOTATIONS, annotation_directory, output_path, read_path
from kolach.run.metadata import join_genome_metadata, load_genome_metadata
from kolach.utils.tables import (
    lookup, parse_distinct, raise_first_problem, read_table, repeated_rows, require_columns, write_records,
)

from . import cazy as cazy_rules
from .evaluate import DATA_DIR, evaluate_pathway, load_rules
from .modules import (
    MODULES_CACHE, MODULES_MATRIX, MODULES_TABLE, evaluate_kegg_modules, load_kegg_modules,
    write_module_reports,
)


# KO signatures retain the old thresholds; only the missing comma is corrected.
KO_MCR = {"K00399", "K00401", "K00402"}
KO_HDR = {"K22480", "K22481", "K22482", "K03388", "K03389", "K03390", "K08264", "K08265"}
KO_FWD_FMD = {"K00200", "K00201", "K00202", "K00203", "K00204", "K00205", "K11260", "K11261"}
KO_RAMX = {"K16183"}
KO_MTXBCA = {"K14080", "K14081", "K04480", "K14082", "K16176", "K16177",
             "K16178", "K16179", "K14083", "K14084", "K16954"}
KO_ACETO = {"K01895", "K00192", "K00193", "K00194", "K00195", "K00197"}
KO_METHANOTROPHY = {"K10944", "K10945", "K10946", "K109440", "K109450", "K109460",
                    "K16157", "K16158", "K16159", "K16160", "K16161", "K16162"}

# Custom IDs are AnnoGuild's refined features, not official six-digit KOs.
# Keep them internally for rule compatibility, while allowing named marker input.
MARKER_IDS = MARKER_FEATURES
NITROGEN_ROLES = [
    ("nitrogen_redox-comammox", "comammox"),
    ("nitrogen_redox-ammonia_oxidation", "ammonia_oxidiser"),
    ("nitrogen_redox-denitrification", "denitrifier"),
    ("nitrogen_redox-nitrate_reduction", "nitrate_reducer"),
    ("nitrogen_redox-nitrite_oxidation", "nitrite_oxidiser"),
    ("nitrogen_redox-nitrogen_fixation", "nitrogen_fixer"),
]
SULFUR_ROLES = [
    ("sulfur_redox-dissimilatory_sulfate_reduction", "sulfate_reducer"),
    ("sulfur_redox-dissimilatory_sulfur_oxidation", "sulfur_oxidiser"),
]
SPECIALISATION_COLUMNS = ["genome", "specialisation", "nitrogen_specialisation", "sulfur_specialisation"]
DETAIL_COLUMNS = ["genome", "pathway", "called", "reaction_coverage", "ko_coverage",
                  "signature_present", "ko_coverage_route", "supporting_features", "missing_features",
                  "missing_signature_features", "required_refinements", "assessment"]


def ko_predict_methanogen(kos: set[str]) -> bool:
    """Apply the original core-plus-route heuristic, including its exclusions."""
    if kos & KO_METHANOTROPHY or not kos & (KO_HDR | KO_MCR):
        return False
    return (len(kos & KO_FWD_FMD) >= 4
            or bool(kos & KO_RAMX) and bool(kos & KO_MTXBCA)
            or len(kos & KO_ACETO) >= 4)


def has_methanotrophy_marker(kos: set[str]) -> bool:
    """Original 'ko_fdh' check, renamed to describe what it actually tests."""
    return bool(kos & KO_METHANOTROPHY)


def parse_bool(value) -> bool:
    """Accept actual booleans and explicit TSV booleans; never bool('False')."""
    if isinstance(value, bool):
        return value
    text = str(value).strip().lower()
    if text in {"true", "1"}:
        return True
    if text in {"false", "0", "", "none", "nan"}:
        return False
    raise ValueError(f"Expected a Boolean pathway call, got {value!r}")


def classify_specialisation(pathways: dict, kos: set[str]) -> dict:
    """Return the original three labels, preserving their priority ordering."""
    called = {pathway for pathway, value in pathways.items() if parse_bool(value)}
    methanogenesis = {
        "hydrogenotrophic_methanogenesis-all", "acetoclastic_methanogenesis-all",
        "methylotrophic_methanogenesis-h2_dependent", "methylotrophic_methanogenesis-h2_independent",
        # Also accept old shortened labels in externally supplied product matrices.
        "methylotrophic_methanogenesis-h2_dep", "methylotrophic_methanogenesis-h2_indep",
    }
    methanotrophy = "carbon_redox-dissimilatory_methanotrophy" in called
    # Parentheses ensure the methanotrophy exclusion applies to BOTH evidence routes.
    if (bool(called & methanogenesis) or ko_predict_methanogen(kos)) and not methanotrophy:
        primary = "methanogen"
    elif methanotrophy and has_methanotrophy_marker(kos):
        primary = "methanotroph"
    elif "Wood_Ljungdahl-acetogen" in called:
        primary = "homoacetogen"
    elif sum(p.startswith("CAZy") for p in called) >= 3 and sum("degradation" in p for p in called) >= 3:
        primary = "generalist"
    elif sum("fermentation" in p for p in called) >= 2:
        primary = "fermenter"
    elif any(p.startswith("CAZy") for p in called):
        primary = "macromolecule_degrader"
    elif any("degradation" in p for p in called):
        primary = "monomer_degrader"
    else:
        primary = ""
    return {
        "specialisation": primary,
        "nitrogen_specialisation": next((role for pathway, role in NITROGEN_ROLES if pathway in called), "None detected"),
        "sulfur_specialisation": next((role for pathway, role in SULFUR_ROLES if pathway in called), ""),
    }


def parse_kos(value: str) -> set[str]:
    """Split whole KO tokens, retaining legacy six-digit refined identifiers."""
    if value.strip() in {"", "-", "None", "nan"}:
        return set()
    tokens = set(re.split(r"[,;\s]+", value.strip()))
    if any(not re.fullmatch(r"K\d{5,6}", token) for token in tokens):
        raise ValueError(f"Invalid KO identifier(s): {value!r}")
    return tokens


def read_annotations(annotation_table, ko_column="accepted_ko", genome_id=None,
                     genome_column=None, gene_genome_map=None) -> dict:
    """Build genome -> gene -> feature sets, retaining unannotated genomes."""
    return _genome_genes(read_table(annotation_table), ko_column, genome_id, genome_column, gene_genome_map)


def _genome_genes(annotations: pl.DataFrame, ko_column, genome_id, genome_column, gene_genome_map) -> dict:
    """Validate an annotation table and convert it to the evaluator's genome -> gene -> KO sets.

    Genomes appear in the map's order (including mapped genomes without
    annotation rows), then in annotation-row order. Checks run in the order the
    original row-by-row reader applied them, so errors are unchanged.
    """
    columns = annotations.columns
    if ko_column not in columns:
        raise ValueError(f"Missing KO column {ko_column!r}")
    if sum(value is not None for value in (genome_id, genome_column, gene_genome_map)) > 1:
        raise ValueError("Choose one of genome_id, genome_column or gene_genome_map")
    genes = annotations["gene_id"] if "gene_id" in columns else None
    if gene_genome_map:
        mapping = _read_gene_genome_map(gene_genome_map)
        known_genomes = list(dict.fromkeys(mapping.values()))
    elif genome_id is not None:
        if not genome_id.strip():
            raise ValueError("Genome ID cannot be empty")
        known_genomes = [genome_id]
    else:
        genome_column = genome_column or "genome"
        if genome_column not in columns:
            raise ValueError("Supply --genome-id, --genome-column or --gene-genome-map")
        known_genomes = []
    if genes is None:
        raise ValueError("Annotation table requires gene_id (rename the DRAM index column when importing)")

    if genome_id is not None:
        genomes = pl.repeat(genome_id, annotations.height, dtype=pl.String, eager=True)
    elif gene_genome_map:
        genomes = lookup(genes, mapping)
    else:
        genomes = annotations[genome_column]
    ko_values = annotations[ko_column]
    kos, ko_errors = parse_distinct(ko_values, parse_kos)
    several = [value for value, found in kos.items() if len(found) > 1]
    checks = [
        ((genes == "") | genomes.is_null() | (genomes == ""),
         lambda row: f"Missing gene or genome mapping for {genes[row]!r}"),
        (repeated_rows(genomes, genes), lambda row: f"Duplicate annotation for {genomes[row]}/{genes[row]}"),
        (ko_values.is_in(list(ko_errors)), lambda row: str(ko_errors[ko_values[row]])),
    ]
    if ko_column == "accepted_ko":
        checks.append((ko_values.is_in(several), lambda row: f"accepted_ko must be a single assignment for "
                                                           f"{genes[row]}; alternatives are not confirmed evidence"))
    raise_first_problem(checks)

    # The evaluator's nested sets; each gene gets its own set because markers edit them in place.
    result = {genome: {} for genome in known_genomes}
    for genome, gene, value in zip(genomes.to_list(), genes.to_list(), ko_values.to_list()):
        result.setdefault(genome, {})[gene] = set(kos[value])
    if not result:
        raise ValueError("No genomes to assess")
    return result


def _read_gene_genome_map(path) -> dict[str, str]:
    """gene -> genome, as written; an empty or repeated gene ID is an error."""
    table = read_table(path)
    if not {"gene_id", "genome"} <= set(table.columns):
        raise ValueError("Gene/genome map requires gene_id and genome columns")
    genes, genomes = table["gene_id"], table["genome"]
    if ((genes == "") | (genomes == "") | genes.is_duplicated()).any():
        raise ValueError("Empty or duplicate gene ID in gene/genome map")
    return dict(zip(genes, genomes))


def add_markers(genomes: dict, marker_table) -> None:
    """Import gene-level marker calls, replacing the corresponding ambiguous KO.

    TSV columns are gene_id, feature, and optionally genome and status. Kolach's
    GraftM table (kolach_graftm_markers.tsv) has a status column; only its
    `refined` rows are used. A missing genome is allowed only for globally unique
    gene IDs. feature accepts marker:pmoA, pmoA, or the legacy K109440.

    A refined marker replaces its parent KO when that KO is the gene's accepted
    call. A marker confirmed from an alternative KO is added beside the accepted
    call. The source annotation table is never modified.
    """
    _add_markers(genomes, read_table(marker_table))


def _add_markers(genomes: dict, markers: pl.DataFrame) -> None:
    columns = set(markers.columns)
    if not {"gene_id", "feature"} <= columns:
        raise ValueError("Marker table requires gene_id and feature columns")
    refined, excluded = markers, markers.clear()
    if "status" in columns:
        # GraftM placed these among non-target homologues (e.g. sHMO, NO
        # dismutase): the gate KO is removed from the gene's evidence.
        excluded = markers.filter(pl.col("status") == "excluded")
        refined = markers.filter(pl.col("status") == "refined")
    locations = {}
    for genome, genes in genomes.items():
        for gene in genes:
            locations.setdefault(gene, []).append(genome)

    def marker_genome(gene, genome):
        candidates = [genome] if "genome" in columns else locations.get(gene, [])
        if len(candidates) != 1 or gene not in genomes.get(candidates[0], {}):
            raise ValueError(f"Unknown or ambiguous marker gene: {gene!r}; supply its genome")
        return candidates[0]

    def column(rows, name):
        return rows[name].to_list() if name in columns else [None] * rows.height

    updates = {}
    for gene, name, genome in zip(column(refined, "gene_id"), column(refined, "feature"), column(refined, "genome")):
        genome = marker_genome(gene, genome)
        name = name.removeprefix("marker:")
        feature = MARKER_IDS.get(name, name)
        if feature not in MARKER_IDS.values():
            raise ValueError(f"Unknown refined marker: {name!r}")
        previous = updates.setdefault((genome, gene), set())
        if any(len(old) == len(feature) == 7 and old[:6] == feature[:6] and old != feature for old in previous):
            raise ValueError(f"Conflicting refinements for {gene}: {previous} and {feature}")
        previous.add(feature)
    for gene, genome, gate_ko in zip(column(excluded, "gene_id"), column(excluded, "genome"),
                                     column(excluded, "gate_ko")):
        genome = marker_genome(gene, genome)
        if not gate_ko:
            raise ValueError("Excluded marker rows need a gate_ko column")
        genomes[genome][gene].discard(gate_ko)
    for (genome, gene), features in updates.items():
        # Mirrors AnnoGuild's replacement, rather than keeping both AMO and pMMO
        # evidence via the ambiguous parent KO after a specific refinement.
        parents = {feature[:6] for feature in features if len(feature) == 7}
        genomes[genome][gene] = (genomes[genome][gene] - parents) | features


def read_product(path) -> tuple[list[str], dict]:
    """Import an existing refined Boolean matrix, preserving its genome order."""
    table = read_table(path)
    columns = table.columns
    genome_column = "genome" if "genome" in columns else "#genome"
    if genome_column not in columns:
        raise ValueError("Product requires genome or #genome column")
    names = [column for column in columns if column != genome_column]
    genomes = table[genome_column]
    # Each distinct cell text is parsed once.
    cells = pl.concat([table[name] for name in names]) if names else pl.Series(dtype=pl.String)
    calls, errors = parse_distinct(cells, parse_bool)

    def bad_cell(name):
        return lambda row: str(errors[table[name][row]])

    # A row's genome is checked before its cells, which are checked in column order.
    checks = [((genomes == "") | ~genomes.is_first_distinct(), lambda row: "Empty or duplicate genome in product")]
    for name in names:
        checks.append((table[name].is_in(list(errors)), bad_cell(name)))
    raise_first_problem(checks)
    parsed = pl.DataFrame({name: lookup(table[name], calls, dtype=pl.Boolean) for name in names})
    # One fresh dictionary per genome (callers add CAZy columns to them).
    by_row = parsed.to_dicts() if names else [{} for _ in range(table.height)]
    return names, dict(zip(genomes, by_row))


def write_tsv(path, columns, rows):
    write_records(rows, path, columns)


GRAFTM_STATUSES = ("refined", "excluded", "unresolved", "superseded", "not_placed")


def marker_summary(marker_table, genomes: dict) -> tuple[dict, dict]:
    """Per-genome GraftM outcome counts (one per protein and package), and the
    accepted gate KOs of proteins GraftM left without any decision.

    A protein counts as unrefined only when its accepted gate KO was unresolved
    or not placed and no package refined, superseded or excluded it; an
    alternative KO that GraftM did not confirm is simply not evidence.
    """
    return _marker_summary(read_table(marker_table), genomes)


def _marker_summary(markers: pl.DataFrame, genomes: dict) -> tuple[dict, dict]:
    counts = {genome: dict.fromkeys(GRAFTM_STATUSES, 0) for genome in genomes}
    unrefined = {genome: set() for genome in genomes}
    if "status" not in markers.columns or markers.is_empty():
        return counts, unrefined
    require_columns(markers, ["gene_id"])
    gene_genome = {gene: genome for genome, genes in genomes.items() for gene in genes}

    def column(name, default):
        return pl.col(name) if name in markers.columns else pl.lit(default, pl.String)

    # A row's own genome, or else the genome its gene was annotated in.
    own_genome = column("genome", "")
    rows = markers.select(
        "gene_id", "status", gate_ko=column("gate_ko", ""), gate_source=column("gate_source", "accepted"),
        genome=pl.when(own_genome != "").then(own_genome)
                 .otherwise(lookup(markers["gene_id"], gene_genome, dtype=pl.String)))
    counted = rows.filter(pl.col("genome").is_in(list(counts)) & pl.col("status").is_in(GRAFTM_STATUSES))
    for genome_name, status_name, count in counted.group_by("genome", "status").len().iter_rows():
        counts[genome_name][status_name] = count

    decided = rows.filter(pl.col("status").is_in(("refined", "superseded", "excluded")))["gene_id"]
    undecided = counted.filter(pl.col("status").is_in(("unresolved", "not_placed")) & (pl.col("gate_ko") != "")
                               & (pl.col("gate_source") == "accepted") & ~pl.col("gene_id").is_in(decided.implode()))
    for genome_name, ko in undecided.select("genome", "gate_ko").iter_rows():
        unrefined[genome_name].add(ko)
    return counts, unrefined


def _module_cache(annotation_table, database_dir) -> Path | None:
    """Resolve `kegg_modules.json`: explicit `--database-dir`, else recorded metadata, else None."""
    if database_dir is not None:
        return Path(database_dir).expanduser().resolve() / MODULES_CACHE
    annotation_table = Path(annotation_table)
    if annotation_table.name != ANNOTATIONS:
        return None
    metadata_path = read_path(annotation_directory(annotation_table), "kolach_specialisation_metadata.json")
    if not metadata_path.is_file():
        return None
    metadata = json.loads(metadata_path.read_text(encoding="utf-8"))
    recorded = metadata.get("kegg_modules") or {}
    if not recorded.get("path"):
        return None
    cache_path = Path(recorded["path"])
    if not cache_path.is_file():
        raise FileNotFoundError(
            f"KEGG module cache {cache_path} recorded by the annotation run is missing; "
            "pass --database-dir with a current cache")
    if recorded.get("sha256") and hashlib.sha256(cache_path.read_bytes()).hexdigest() != recorded["sha256"]:
        warnings.warn(f"KEGG module cache {cache_path} changed since the annotation run; "
                      "module results may differ", stacklevel=3)
    return cache_path


def specialise(annotation_table, output_dir, *, genome_id=None, genome_column=None,
               gene_genome_map=None, ko_column="accepted_ko", markers=None,
               cazy_from_dbcan=False, product_table=None, cazy_product=None,
               reaction_threshold=0.7, ko_threshold=0.6, reactions_file=None,
               pathways_file=None, graftm_manifest=None, graftm_bundle=None, database_dir=None,
               include_signature=False, write_matrices=False, organized=False,
               metadata_path=None) -> dict[str, Path]:
    """Run genome-level analysis offline, using a KEGG module cache when supplied.

    `kolach annotate --add-specialisations` supplies `markers` (the GraftM table)
    and `cazy_from_dbcan=True`. `product_table` and `cazy_product` import legacy
    AnnoGuild matrices; they are kept for parity tests and the Python API only.
    """
    if cazy_from_dbcan and cazy_product:
        raise ValueError("Choose dbCAN-derived CAZy calls or an imported CAZy product, not both")
    for threshold in (reaction_threshold, ko_threshold):
        if not math.isfinite(threshold) or not 0 <= threshold <= 1:
            raise ValueError("Coverage thresholds must be finite and within [0, 1]")

    genome_metadata = (
        load_genome_metadata(metadata_path, reserved_columns=SPECIALISATION_COLUMNS)
        if metadata_path is not None else None
    )

    module_cache = _module_cache(annotation_table, database_dir)
    if module_cache is not None:
        if not module_cache.is_file():
            raise FileNotFoundError(f"KEGG module cache {module_cache} is missing; run `kolach download`")
        module_cache = module_cache.resolve()
        modules, module_digest = load_kegg_modules(module_cache)
    elif include_signature or write_matrices:
        raise ValueError("KEGG module output requires a cache; supply --database-dir after running `kolach download`")

    # 1. Aggregate the selected accepted annotations and optional refinements.
    # Each input table is read once; the annotations are reused for CAZy evidence.
    annotations = read_table(annotation_table)
    genomes = _genome_genes(annotations, ko_column, genome_id, genome_column, gene_genome_map)
    if module_cache is not None:
        # KEGG definitions use the selected KOs before AnnoGuild's marker refinements.
        genome_kos = {genome: set().union(*genes.values()) for genome, genes in genomes.items()}
        module_rows = evaluate_kegg_modules(
            modules, genome_kos, reaction_threshold=reaction_threshold, ko_threshold=ko_threshold,
            include_signature=include_signature,
        )
    marker_table = read_table(markers) if markers else None
    marker_counts, unrefined_gates = _marker_summary(marker_table, genomes) if markers else ({}, {})
    if markers:
        _add_markers(genomes, marker_table)
    features = {genome: set().union(*genes.values()) for genome, genes in genomes.items()}

    # 2. Evaluate bundled rules, or import an already evaluated legacy product.
    details = []
    if product_table:
        pathway_names, products = read_product(product_table)
        unknown = set(products) - set(genomes)
        if unknown:
            raise ValueError(f"Product genomes lack annotation inventory: {sorted(unknown)}")
    else:
        rules = load_rules(reactions_file, pathways_file)
        pathway_names = [rule.pathway_id for rule in rules]
        products = {}
        for genome in sorted(genomes):
            products[genome] = {}
            for rule in rules:
                result = evaluate_pathway(rule, features[genome], reaction_threshold, ko_threshold)
                # A successful rule is supported even if some optional refinements
                # are unavailable. An unsuccessful rule needing an unassessed
                # refinement is unresolved, not a claim that the pathway is absent.
                required = set(filter(None, result["required_refinements"].split(";")))
                # With GraftM results, a refinement is unresolved only when a
                # protein carrying its gate KO could not be refined.
                if markers is None:
                    assessed = required <= features[genome]
                else:
                    assessed = not any(ko[:6] in unrefined_gates[genome] for ko in required)
                result["assessment"] = "supported" if result["called"] else "not_detected" if assessed else "unresolved_refinement"
                products[genome][rule.pathway_id] = result["called"]
                details.append({"genome": genome, **result})

    # 3. CAZy substrates: DRAM2 family/EC rules on dbCAN evidence, or an
    # imported legacy matrix (API only).
    cazy_details = None
    signature_calls = {}
    if cazy_from_dbcan:
        gene_genomes = {gene: genome for genome, genes in genomes.items() for gene in genes}
        calls, signature_calls, cazy_details = cazy_rules.call_substrates(
            cazy_rules.gene_pairs_by_genome(annotations, gene_genomes, genomes))
        for name in cazy_rules.POLYMER_GROUPS:
            if name not in pathway_names:
                pathway_names.append(name)
        for genome in products:
            products[genome].update(calls[genome])
    elif cazy_product:
        names, cazy = read_product(cazy_product)
        names = [name for name in names if name.startswith("CAZy")]
        if not names or set(products) != set(cazy):
            raise ValueError("CAZy product must contain CAZy columns and exactly the assessed genomes")
        for name in names:
            if name not in pathway_names:
                pathway_names.append(name)
        for genome in products:
            products[genome].update({name: cazy[genome][name] for name in names})

    # 4. Apply the original priorities; preserve empty cells and 'None detected'.
    specialisations = []
    assessments = []
    # With one named genome (e.g. one genome of a multi-genome run), the other
    # metadata rows are expected, so only a missing genome is worth a warning.
    joined_metadata = (
        join_genome_metadata(products.keys(), genome_metadata, warn_unmatched=genome_id is None)
        if genome_metadata is not None else None
    )
    if genome_metadata is not None and genome_id is not None:
        missing = [genome for genome in products if genome not in genome_metadata.rows]
        if missing:
            warnings.warn(f"Genome(s) missing from metadata '{genome_metadata.path.name}' "
                          f"(filled with '-'): {', '.join(missing)}", UserWarning, stacklevel=2)
    cazy_assessment = ("dbcan" if cazy_from_dbcan else "imported_product" if cazy_product
                       or any(name.startswith("CAZy") for name in pathway_names) else "unassessed")
    for genome, calls in products.items():
        labels = classify_specialisation(calls, features[genome])
        row = {"genome": genome, **labels}
        if joined_metadata is not None:
            row.update(joined_metadata[genome])
        specialisations.append(row)
        counts = marker_counts.get(genome, {})
        # Comparison only: the primary label if CAZy used signature pairs only.
        signature_label = (classify_specialisation({**calls, **signature_calls[genome]}, features[genome])["specialisation"]
                           if genome in signature_calls else "")
        assessments.append({
            "genome": genome,
            "cazy_assessment": cazy_assessment,
            "refinement_assessment": "imported_product" if product_table else "assessed" if markers is not None else "partial_or_unassessed",
            **{f"graftm_{status}": counts.get(status, "") for status in GRAFTM_STATUSES},
            "specialisation_cazy_signature_only": signature_label,
            "supported_pathways": ";".join(name for name, call in calls.items() if call),
            "nitrogen_roles": ";".join(role for name, role in NITROGEN_ROLES if calls.get(name)),
            "sulfur_roles": ";".join(role for name, role in SULFUR_ROLES if calls.get(name)),
            "ko_methanogen": ko_predict_methanogen(features[genome]),
            "methanotrophy_marker": has_methanotrophy_marker(features[genome]),
        })

    # 5. Write legacy schemas separately from explanations and reproducibility data.
    out = Path(output_dir)
    paths = {name: output_path(out, filename, organized=organized) for name, filename in {
        "product": "kolach_product_refined.tsv",
        "specialisations": "kolach_specialisations.tsv",
        "pathways": "kolach_metabolic_pathways.tsv",
        "assessment": "kolach_specialisation_assessment.tsv",
        "metadata": "kolach_specialisation_metadata.json",
        "cazy": "kolach_cazy_substrates.tsv",
    }.items()}
    for parent in {path.parent for path in paths.values()}:
        parent.mkdir(parents=True, exist_ok=True)
    write_tsv(paths["product"], ["genome", *pathway_names],
              [{"genome": genome, **calls} for genome, calls in products.items()])
    spec_columns = (
        [*SPECIALISATION_COLUMNS, *genome_metadata.columns]
        if genome_metadata is not None else SPECIALISATION_COLUMNS
    )
    write_tsv(paths["specialisations"], spec_columns, specialisations)
    write_tsv(paths["pathways"], DETAIL_COLUMNS, details)
    assessment_columns = list(assessments[0]) if assessments else ["genome"]
    write_tsv(paths["assessment"], assessment_columns, assessments)
    if cazy_details is not None:
        cazy_rules.write_details(paths["cazy"], cazy_details)
    else:
        del paths["cazy"]
    provenance = json.loads((DATA_DIR / "manifest.json").read_text(encoding="utf-8"))
    inputs = {"annotations": annotation_table, "genome_map": gene_genome_map, "markers": markers,
              "product": product_table, "cazy_product": cazy_product,
              "genome_metadata": str(genome_metadata.path) if genome_metadata is not None else None,
              **({f"cazy_rules_{name}": path for name, path in cazy_rules.RULE_SHEETS.items()}
                 if cazy_from_dbcan else {}),
              "graftm_placements": PLACEMENTS_FILE if markers else None}
    rule_inputs = {} if product_table else {"reactions": reactions_file or DATA_DIR / "reactions.tsv",
                                           "pathways": pathways_file or DATA_DIR / "pathways.tsv"}
    provenance.update({
        "reaction_threshold": reaction_threshold, "ko_threshold": ko_threshold,
        "ko_column": ko_column, "genome_id": genome_id, "genome_column": genome_column,
        "evidence_policy": ("selected KO column; an alternative KO contributes only as a GraftM-refined marker"
                            if markers else "selected KO column only; alternative_kos are never added"),
        "cazy_policy": ("DRAM2 family/EC substrate rules on dbCAN evidence; polymer groups only"
                        if cazy_from_dbcan else "imported_product" if cazy_product else "unassessed"),
        "cazy_rules_source": cazy_rules.RULES_SOURCE if cazy_from_dbcan else None,
        "cazy_polymer_groups": {name: list(aliases) for name, aliases in cazy_rules.POLYMER_GROUPS.items()}
                               if cazy_from_dbcan else None,
        "graftm_bundle": (json.loads(Path(graftm_manifest).read_text(encoding="utf-8"))
                          if graftm_manifest and Path(graftm_manifest).is_file() else graftm_bundle),
        "pathway_evaluation": "imported_product" if product_table else "legacy_compatible",
        "genome_metadata": ({
            "path": str(genome_metadata.path),
            "sha256": genome_metadata.sha256,
            "id_column": genome_metadata.id_column,
            "columns": list(genome_metadata.columns),
        } if genome_metadata is not None else None),
        "inputs": {name: {"path": str(Path(path).resolve()), "sha256": hashlib.sha256(Path(path).read_bytes()).hexdigest()}
                   for name, path in {**inputs, **rule_inputs}.items() if path is not None},
    })
    modules_path = output_path(out, MODULES_TABLE, organized=organized)
    if module_cache is not None:
        modules_path.parent.mkdir(parents=True, exist_ok=True)
        paths.update(write_module_reports(modules_path.parent, module_rows, genomes, write_matrices))
        provenance["kegg_modules"] = {
            "path": str(module_cache), "sha256": module_digest,
            "include_signature": include_signature, "write_matrices": write_matrices,
        }
    paths["metadata"].write_text(json.dumps(provenance, indent=2) + "\n", encoding="utf-8")
    if module_cache is None:
        modules_path.unlink(missing_ok=True)
    if module_cache is None or not write_matrices:
        output_path(out, MODULES_MATRIX, organized=organized).unlink(missing_ok=True)
    return paths
