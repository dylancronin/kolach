"""Frozen AnnoGuild-parity pathway scorer: src/kolach/metabolism/evaluate.py at kolach commit 6ced9d6.

This oracle reproduces AnnoGuild's coverage, including the three behaviours that
kolach later corrected: absent reactions left out of the KO denominator, an AND
containing an absent OR group yielding no candidates, and independent
reaction/KO maxima over routes. Do not modify it to make tests pass.
"""

from itertools import product
import re



# Helpers copied from 6ced9d6 so later changes to kolach cannot alter the oracle.
# Rules and expressions are read by attribute (kind, token, children,
# reactions, routes, signature); kolach's dataclasses fit.
Expression = PathwayRule = object


def expression_tokens(expression) -> set[str]:
    if expression.kind == "token":
        return {expression.token}
    return set().union(*(expression_tokens(child) for child in expression.children))


def signature_present(expression, features: set[str]) -> bool:
    """Signatures use strict Boolean logic: every AND member is required."""
    if expression.kind == "token":
        return expression.token in features
    calls = [signature_present(child, features) for child in expression.children]
    return all(calls) if expression.kind == "and" else any(calls)


def reaction_options(expression: Expression, features: set[str]) -> list[tuple[str, ...]]:
    """Return alternative KO requirements eligible for legacy coverage scoring.

    Missing AND subunits remain in the denominator. Entirely absent OR alternatives
    are skipped. A reaction is partially present if *any* of its KOs is present;
    strict AND is used only for signatures, not this legacy presence check.
    """
    if expression.kind == "token":
        return [(expression.token,)]
    if expression.kind == "or":
        return [option for child in expression.children
                if expression_tokens(child) & features
                for option in reaction_options(child, features)]
    return [sum(combination, ()) for combination in product(
        *(reaction_options(child, features) for child in expression.children)
    )]


def evaluate_pathway(rule: PathwayRule, features: set[str],
                     reaction_threshold=0.7, ko_threshold=0.6) -> dict:
    """Score one genome/pathway using AnnoGuild's two independent maxima.

    A completely absent reaction contributes zero to reaction coverage, but its
    KOs are excluded from KO coverage. Repeated KOs in different reactions count
    separately. Keep these unusual legacy choices explicit rather than silently
    changing the scientific method during a refactor.
    """
    reaction_coverage = 0.0
    best_ko_coverage = 0.0
    best_required = ()
    best_route = ()
    for route in rule.routes:
        observed = [bool(expression_tokens(rule.reactions[r]) & features) for r in route]
        reaction_coverage = max(reaction_coverage, sum(observed) / len(route))
        # Dynamic programming stores only distinct (found,total) counts, avoiding
        # enumerating every combination of enzyme alternatives across reactions.
        counts = {(0, 0): ()}
        for reaction, present in zip(route, observed):
            options = reaction_options(rule.reactions[reaction], features) if present else [()]
            updated = {}
            for (found, total), required in counts.items():
                for option in options:
                    key = (found + sum(ko in features for ko in option), total + len(option))
                    updated.setdefault(key, required + option)
            counts = updated
        for (found, total), required in counts.items():
            coverage = found / total if total else 0.0
            if coverage > best_ko_coverage:
                best_ko_coverage, best_required, best_route = coverage, required, route

    signature_ok = rule.signature is None or signature_present(rule.signature, features)
    required = set(best_required)
    # Include all alternatives for entirely missing reactions in the selected
    # route. These are explanatory candidates, not additional KO denominators.
    for reaction in best_route:
        tokens = expression_tokens(rule.reactions[reaction])
        if not tokens & features:
            required.update(tokens)
    if not best_route:
        required = set().union(*(expression_tokens(e) for e in rule.reactions.values()))
    all_required = set().union(*(expression_tokens(e) for e in rule.reactions.values()))
    signature_required = expression_tokens(rule.signature) if rule.signature else set()
    called = (signature_ok and reaction_coverage > 0
              and reaction_coverage >= reaction_threshold and best_ko_coverage >= ko_threshold)
    # Additional reports never change the Boolean product or specialization schema.
    return {
        "pathway": rule.pathway_id,
        "called": called,
        "reaction_coverage": reaction_coverage,
        "ko_coverage": best_ko_coverage,
        "signature_present": signature_ok,
        "ko_coverage_route": "+".join(best_route),
        "supporting_features": ";".join(sorted(all_required & features)),
        "missing_features": ";".join(sorted(required - features)),
        "missing_signature_features": ";".join(sorted(signature_required - features)),
        "required_refinements": ";".join(sorted(k for k in all_required | signature_required
                                                  if re.fullmatch(r"K\d{6}", k))),
    }
