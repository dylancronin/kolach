"""Evaluate EMERGE rules with expressions and counts, rather than graphs.

There are three distinct uses of the same grammar: KO combinations inside
reactions, numbered reactions inside pathways, and strict signature requirements.
Coverage departs from AnnoGuild in three documented ways (docs/specialisation.md):
absent reactions stay in the KO denominator, an AND containing an absent OR group
keeps that slot as missing, and both coverages come from the same route. As in
AnnoGuild, a reaction with evidence is scored only on its alternatives that have
evidence.
"""

from dataclasses import dataclass
from itertools import product
from pathlib import Path
import re

from kolach.utils.tables import read_table


DATA_DIR = Path(__file__).parent / "data"


@dataclass(frozen=True)
class Expression:
    """A token, an AND (+), or an OR (,); children retain definition order."""

    kind: str
    token: str = ""
    children: tuple = ()


def parse_expression(definition: str) -> Expression:
    """Parse parentheses, '+' and ','; AND binds more tightly than OR.

    Example: '(K00001+K00002),K00003' is OR(AND(K00001,K00002),K00003).
    No Python evaluation or graph library is involved.
    """
    tokens = re.findall(r"[A-Za-z0-9_:.-]+|[()+,]|\S", definition)
    position = 0

    def parse_group(separator, child_parser, kind):
        nonlocal position
        children = [child_parser()]
        while position < len(tokens) and tokens[position] == separator:
            position += 1
            children.append(child_parser())
        return children[0] if len(children) == 1 else Expression(kind, children=tuple(children))

    def parse_atom():
        nonlocal position
        if position == len(tokens):
            raise ValueError(f"Missing token in rule: {definition!r}")
        token = tokens[position]
        position += 1
        if token == "(":
            expression = parse_or()
            if position == len(tokens) or tokens[position] != ")":
                raise ValueError(f"Unbalanced parentheses: {definition!r}")
            position += 1
            return expression
        if not re.fullmatch(r"[A-Za-z0-9_:.-]+", token):
            raise ValueError(f"Unexpected token {token!r} in rule: {definition!r}")
        return Expression("token", token=token)

    def parse_and():
        return parse_group("+", parse_atom, "and")

    def parse_or():
        return parse_group(",", parse_and, "or")

    expression = parse_or()
    if position != len(tokens):
        raise ValueError(f"Unexpected trailing tokens in rule: {definition!r}")
    return expression


def expression_tokens(expression: Expression) -> set[str]:
    if expression.kind == "token":
        return {expression.token}
    return set().union(*(expression_tokens(child) for child in expression.children))


def signature_present(expression: Expression, features: set[str]) -> bool:
    """Signatures use strict Boolean logic: every AND member is required."""
    if expression.kind == "token":
        return expression.token in features
    calls = [signature_present(child, features) for child in expression.children]
    return all(calls) if expression.kind == "and" else any(calls)


def reaction_counts(expression: Expression, features: set[str]) -> dict[tuple[int, int], tuple[str, ...]]:
    """Map each distinct (found, required) count over a reaction's alternatives to its KOs.

    An OR group with evidence offers only its alternatives that have evidence:
    the genome is scored on the enzyme it appears to use. An OR group with no
    evidence offers all of them and is reported as all of its KOs. A missing AND
    member (a single KO or a group) always stays in the denominator. The first
    alternative in definition order represents each count.
    """
    if expression.kind == "token":
        return {(int(expression.token in features), 1): (expression.token,)}
    if expression.kind == "or":
        tokens = expression_tokens(expression)
        evidenced = [child for child in expression.children
                     if expression_tokens(child) & features]
        merged = {}
        for child in evidenced or expression.children:
            for key, kos in reaction_counts(child, features).items():
                merged.setdefault(key, kos)
        if not evidenced:
            return {key: tuple(sorted(tokens)) for key in merged}
        return merged
    children = [reaction_counts(child, features) for child in expression.children]
    combined = {(0, 0): ()}
    for counts in children:
        combined = _add_counts(combined, counts)
    return combined


def _add_counts(left: dict, right: dict) -> dict:
    """All sums of one (found, required) count from each side, keeping the first KOs."""
    result = {}
    for (found, total), kos in left.items():
        for (more_found, more_total), more_kos in right.items():
            result.setdefault((found + more_found, total + more_total), kos + more_kos)
    return result


def pathway_routes(expression: Expression) -> list[tuple[str, ...]]:
    """Expand numbered reaction alternatives into explicit pathway routes."""
    if expression.kind == "token":
        return [(expression.token,)]
    children = [pathway_routes(child) for child in expression.children]
    if expression.kind == "or":
        return [route for alternatives in children for route in alternatives]
    return [sum(combination, ()) for combination in product(*children)]


@dataclass(frozen=True)
class PathwayRule:
    pathway_id: str
    reactions: dict[str, Expression]
    routes: tuple
    signature: Expression | None


def read_tsv(path) -> tuple[list[str], list[dict[str, str]]]:
    """Read a TSV as (columns, row dictionaries) of literal text, without numeric/Boolean coercion.

    Kept for existing callers; Kolach's own pipelines use `kolach.utils.tables.read_table`.
    """
    frame = read_table(path)
    return frame.columns, frame.to_dicts()


def load_rules(reactions_file=None, pathways_file=None) -> list[PathwayRule]:
    """Load explicit reaction IDs and validate all references before evaluation."""
    reaction_table = read_table(reactions_file or DATA_DIR / "reactions.tsv")
    reactions = {}
    # Rule rows are parsed one by one: each is an expression with its own validation.
    for row in reaction_table.to_dicts():
        key = (row["pathway"], row["reaction_id"])
        if key in reactions:
            raise ValueError(f"Duplicate reaction: {key}")
        expression = parse_expression(row["definition"])
        if any(not re.fullmatch(r"K\d{5,6}", token)
               for token in expression_tokens(expression)):
            raise ValueError(f"Invalid KO/custom feature in reaction {key}")
        reactions[key] = expression

    pathway_table = read_table(pathways_file or DATA_DIR / "pathways.tsv")
    rules = []
    seen = set()
    for row in pathway_table.to_dicts():
        pathway_id = row["pathway"] + "-" + row["subpathway"]
        if pathway_id in seen:
            raise ValueError(f"Duplicate pathway: {pathway_id}")
        seen.add(pathway_id)
        routes = pathway_routes(parse_expression(row["reaction"]))
        ids = {reaction for route in routes for reaction in route}
        missing = ids - {key[1] for key in reactions if key[0] == row["pathway"]}
        if missing:
            raise ValueError(f"Unknown reactions in {pathway_id}: {sorted(missing)}")
        signature = row["signature_definition"].strip()
        signature_expression = parse_expression(signature) if signature else None
        if signature_expression and any(not re.fullmatch(r"K\d{5,6}", token)
                                        for token in expression_tokens(signature_expression)):
            raise ValueError(f"Invalid signature KO/custom feature in {pathway_id}")
        rules.append(PathwayRule(
            pathway_id,
            {reaction: reactions[row["pathway"], reaction] for reaction in ids},
            tuple(routes), signature_expression,
        ))
    return rules


def route_score(rule: PathwayRule, route, features: set[str]) -> tuple[float, float, tuple[str, ...]]:
    """(reaction coverage, KO coverage, KOs counted as required) of one route.

    Reaction coverage is reactions with any KO / reactions. KO coverage is
    found / required KOs over *all* the route's reactions, choosing the
    alternatives with the highest ratio.
    """
    observed = [bool(expression_tokens(rule.reactions[r]) & features) for r in route]
    reaction_coverage = sum(observed) / len(route)
    # Keep only distinct (found, required) totals rather than enumerating
    # every combination of enzyme alternatives across reactions.
    counts = {(0, 0): ()}
    for reaction in route:
        counts = _add_counts(counts, reaction_counts(rule.reactions[reaction], features))
    (found, total), required = max(counts.items(), key=lambda item: (item[0][0] / item[0][1], item[0][0]))
    return reaction_coverage, found / total, required


def route_passes_thresholds(reaction_coverage, ko_coverage, reaction_threshold=0.7, ko_threshold=0.6) -> bool:
    return reaction_coverage > 0 and reaction_coverage >= reaction_threshold and ko_coverage >= ko_threshold


def evaluate_pathway(rule: PathwayRule, features: set[str],
                     reaction_threshold=0.7, ko_threshold=0.6) -> dict:
    """Score one genome/pathway on its best route.

    Each route gets a reaction coverage (reactions with any KO / reactions) and a
    KO coverage (found / required KOs over *all* its reactions, choosing the
    alternatives with the highest ratio). A route passes when both reach their
    thresholds. The reported route is the passing route with the highest KO then
    reaction coverage (else the same ranking over all routes; ties keep definition
    order), and both coverages describe that route. A wholly absent reaction
    scores 0 on every alternative, so the ratio maximisation counts its smallest.
    Repeated KOs in different reactions count separately (AnnoGuild behaviour).
    """
    best_key = None
    for route in rule.routes:
        route_reaction_coverage, route_ko_coverage, route_required = route_score(rule, route, features)
        passes = route_passes_thresholds(route_reaction_coverage, route_ko_coverage, reaction_threshold, ko_threshold)
        key = (passes, route_ko_coverage, route_reaction_coverage)
        if best_key is None or key > best_key:
            best_key, best_route, best_required = key, route, route_required
    route_passes, ko_coverage, reaction_coverage = best_key

    signature_ok = rule.signature is None or signature_present(rule.signature, features)
    all_required = set().union(*(expression_tokens(e) for e in rule.reactions.values()))
    # With no evidence at all, every candidate in the pathway is reported missing.
    required = set(best_required) if reaction_coverage else all_required
    signature_required = expression_tokens(rule.signature) if rule.signature else set()
    called = signature_ok and route_passes
    # Additional reports never change the Boolean product or specialization schema.
    return {
        "pathway": rule.pathway_id,
        "called": called,
        "reaction_coverage": reaction_coverage,
        "ko_coverage": ko_coverage,
        "signature_present": signature_ok,
        "ko_coverage_route": "+".join(best_route),
        "supporting_features": ";".join(sorted(all_required & features)),
        "missing_features": ";".join(sorted(required - features)),
        "missing_signature_features": ";".join(sorted(signature_required - features)),
        "required_refinements": ";".join(sorted(k for k in all_required | signature_required
                                                  if re.fullmatch(r"K\d{6}", k))),
    }
