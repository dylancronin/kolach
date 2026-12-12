#!/usr/bin/env python3
"""Generate Markdown CLI reference documentation from kolach.cli.build_parser().

Usage:
    PYTHONPATH=src python scripts/generate_cli_docs.py
    PYTHONPATH=src python scripts/generate_cli_docs.py --output docs/cli-reference.md
    PYTHONPATH=src python scripts/generate_cli_docs.py --check
"""

from __future__ import annotations

import argparse
import os
from pathlib import Path
import re
import sys
import textwrap

REPO_ROOT = Path(__file__).resolve().parent.parent
DEFAULT_OUTPUT = REPO_ROOT / "docs" / "cli-reference.md"

GROUP_TITLE_MAP = {
    "options": "Options",
    "optional arguments": "Options",
    "positional arguments": "Positional arguments",
}


def _load_build_parser():
    src_dir = str(REPO_ROOT / "src")
    if src_dir not in sys.path:
        sys.path.insert(0, src_dir)
    from kolach.cli import build_parser

    return build_parser


def _escape_cell(text: str) -> str:
    """Normalize text for safe inclusion inside a Markdown table cell."""
    collapsed = " ".join(text.split())
    return collapsed.replace("|", "\\|")


def _format_flags(action: argparse.Action) -> str:
    if not action.option_strings:
        name = action.metavar if isinstance(action.metavar, str) else action.dest
        return f"`{name}`"
    return ", ".join(f"`{opt}`" for opt in action.option_strings)


def _format_choices_or_type(action: argparse.Action) -> str:
    if action.choices is not None:
        return ", ".join(f"`{c}`" for c in action.choices)
    if isinstance(
        action,
        (
            argparse._StoreTrueAction,
            argparse._StoreFalseAction,
            argparse._VersionAction,
            argparse.BooleanOptionalAction,
        ),
    ):
        return "flag"
    if action.metavar is not None:
        if isinstance(action.metavar, tuple):
            return ", ".join(f"`{m}`" for m in action.metavar)
        return f"`{action.metavar}`"
    if action.nargs in ("+", "*"):
        return f"`{action.dest.upper()} ...`"
    if action.type is not None:
        type_name = getattr(action.type, "__name__", str(action.type))
        return f"`{type_name}`"
    if action.option_strings:
        return f"`{action.dest.upper()}`"
    return "—"


def _format_default(action: argparse.Action) -> str:
    if action.required:
        return "*required*"
    if isinstance(action, argparse._VersionAction):
        return "—"
    default = action.default
    if default is None or default is argparse.SUPPRESS:
        return "—"
    if isinstance(default, bool):
        return f"`{default}`"
    if isinstance(default, (list, tuple)):
        if not default:
            return "—"
        return ", ".join(f"`{item}`" for item in default)
    return f"`{default}`"


def _escape_html_placeholders(text: str) -> str:
    """Escape angle-bracket placeholders (e.g. <genome>) outside inline code."""
    parts = text.split("`")
    for idx in range(0, len(parts), 2):
        parts[idx] = re.sub(r"<(?=[a-zA-Z/])", "&lt;", parts[idx])
    return "`".join(parts)


def _format_help(action: argparse.Action) -> str:
    text = action.help or ""
    if text == argparse.SUPPRESS:
        return ""
    if "%(default)s" in text:
        text = text.replace("%(default)s", str(action.default))
    if "%(prog)s" in text:
        text = text.replace("%(prog)s", "kolach")
    repo_prefix = str(REPO_ROOT) + "/"
    if repo_prefix in text:
        text = text.replace(repo_prefix, "")
    return _escape_html_placeholders(_escape_cell(text))


def _visible_actions(group: argparse._ArgumentGroup) -> list[argparse.Action]:
    actions: list[argparse.Action] = []
    for action in group._group_actions:
        if isinstance(action, (argparse._HelpAction, argparse._SubParsersAction)):
            continue
        if action.help == argparse.SUPPRESS:
            continue
        actions.append(action)
    return actions


def _format_usage(parser: argparse.ArgumentParser) -> str:
    old_columns = os.environ.get("COLUMNS")
    # Never wrap: Python 3.11 and 3.13 argparse wrap usage lines differently.
    os.environ["COLUMNS"] = "100000"
    try:
        usage = parser.format_usage().strip()
    finally:
        if old_columns is None:
            os.environ.pop("COLUMNS", None)
        else:
            os.environ["COLUMNS"] = old_columns
    if usage.startswith("usage: "):
        usage = usage[len("usage: ") :]
    return usage


def _render_group_table(actions: list[argparse.Action]) -> list[str]:
    lines = [
        "| Flag | Type / Choices | Default | Description |",
        "| :--- | :--- | :--- | :--- |",
    ]
    for action in actions:
        flags = _format_flags(action)
        kind = _format_choices_or_type(action)
        default = _format_default(action)
        desc = _format_help(action)
        lines.append(f"| {flags} | {kind} | {default} | {desc} |")
    return lines


def _render_epilog(epilog: str, heading_level: str = "###") -> list[str]:
    cleaned = textwrap.dedent(epilog).strip()
    if not cleaned:
        return []
    lines = cleaned.splitlines()
    heading = "Examples"
    if lines and lines[0].strip().lower().rstrip(":") in ("example", "examples"):
        lines = lines[1:]
        body = textwrap.dedent("\n".join(lines)).strip()
    else:
        body = cleaned
    if not body:
        return []
    return [
        f"{heading_level} {heading}",
        "",
        "```bash",
        body,
        "```",
        "",
    ]


def _extract_subparsers(
    parser: argparse.ArgumentParser,
) -> tuple[dict[str, argparse.ArgumentParser], dict[str, str]]:
    subparsers: dict[str, argparse.ArgumentParser] = {}
    short_helps: dict[str, str] = {}
    for action in parser._actions:
        if isinstance(action, argparse._SubParsersAction):
            for pseudo in getattr(action, "_choices_actions", []):
                short_helps[pseudo.dest] = pseudo.help or ""
            seen_ids: set[int] = set()
            for name, sub in action.choices.items():
                if id(sub) in seen_ids:
                    continue
                seen_ids.add(id(sub))
                subparsers[name] = sub
    return subparsers, short_helps


def _first_sentence(text: str | None) -> str:
    if not text:
        return ""
    collapsed = " ".join(text.split())
    for sep in (". ", "\n"):
        if sep in collapsed:
            return collapsed.split(sep, 1)[0] + "."
    return collapsed


def render_cli_docs(parser: argparse.ArgumentParser) -> str:
    subparsers, short_helps = _extract_subparsers(parser)
    out: list[str] = [
        "<!-- Generated by scripts/generate_cli_docs.py from kolach.cli.build_parser(). -->",
        "<!-- Do not edit manually; regenerate with: PYTHONPATH=src python scripts/generate_cli_docs.py -->",
        "",
        "# CLI Reference",
        "",
    ]

    if parser.description:
        out.append(" ".join(parser.description.split()))
        out.append("")

    out.extend(
        [
            "## `kolach`",
            "",
            "```text",
            _format_usage(parser),
            "```",
            "",
        ]
    )

    for group in parser._action_groups:
        actions = _visible_actions(group)
        if not actions:
            continue
        title = GROUP_TITLE_MAP.get(group.title or "", group.title or "Options")
        out.append(f"### {title}")
        out.append("")
        if group.description:
            out.append(" ".join(group.description.split()))
            out.append("")
        out.extend(_render_group_table(actions))
        out.append("")

    if subparsers:
        out.extend(
            [
                "### Subcommands",
                "",
                "| Command | Summary |",
                "| :--- | :--- |",
            ]
        )
        for name, sub in subparsers.items():
            summary = short_helps.get(name) or _first_sentence(sub.description)
            out.append(f"| [`kolach {name}`](#kolach-{name}) | {_escape_cell(summary)} |")
        out.append("")

    if parser.epilog:
        out.extend(_render_epilog(parser.epilog, heading_level="###"))

    for name, sub in subparsers.items():
        out.append("---")
        out.append("")
        out.append(f"## `kolach {name}`")
        out.append("")
        desc = sub.description or short_helps.get(name)
        if desc:
            out.append(" ".join(desc.split()))
            out.append("")
        out.extend(
            [
                "```text",
                _format_usage(sub),
                "```",
                "",
            ]
        )

        for group in sub._action_groups:
            actions = _visible_actions(group)
            if not actions:
                continue
            title = GROUP_TITLE_MAP.get(group.title or "", group.title or "Options")
            out.append(f"### {title}")
            out.append("")
            if group.description:
                out.append(" ".join(group.description.split()))
                out.append("")
            out.extend(_render_group_table(actions))
            out.append("")

        if sub.epilog:
            out.extend(_render_epilog(sub.epilog, heading_level="###"))

    return "\n".join(out).rstrip() + "\n"


def main(argv: list[str] | None = None) -> int:
    arg_parser = argparse.ArgumentParser(
        description="Generate Markdown CLI reference from kolach.cli.build_parser()."
    )
    arg_parser.add_argument(
        "-o",
        "--output",
        type=Path,
        default=DEFAULT_OUTPUT,
        help=f"Output Markdown path (default: {DEFAULT_OUTPUT}).",
    )
    arg_parser.add_argument(
        "--check",
        action="store_true",
        help="Verify that the existing file matches the generated output without writing.",
    )
    args = arg_parser.parse_args(argv)

    build_parser = _load_build_parser()
    content = render_cli_docs(build_parser())

    if args.check:
        if not args.output.exists():
            print(f"CLI reference file missing: {args.output}", file=sys.stderr)
            return 1
        existing = args.output.read_text(encoding="utf-8")
        if existing != content:
            print(
                f"CLI reference is out of date: {args.output}. "
                "Re-run `PYTHONPATH=src python scripts/generate_cli_docs.py`.",
                file=sys.stderr,
            )
            return 1
        return 0

    args.output.parent.mkdir(parents=True, exist_ok=True)
    args.output.write_text(content, encoding="utf-8")
    print(f"Wrote {args.output} ({len(content.splitlines())} lines)")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
