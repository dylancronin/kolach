"""Objective size and complexity measures of the table code in each implementation.

    python tests/polars_migration_validation/code_metrics.py

For each module the pandas or polars migration touched, and for each
implementation's source tree, it counts (with the standard library's ast and
tokenize modules):

- sloc: lines holding code (not blank, not only a comment or docstring);
- functions, mean_function_sloc, max_function_sloc;
- branches: if/for/while/try/with/boolean-operator/comprehension nodes, a
  McCabe-style decision count;
- lambdas;
- max_chain: the longest chain of attribute calls (`a.b().c().d()` is 3);
- dataframe_calls: calls whose attribute name is a pandas/polars table method,
  a rough measure of how much library vocabulary a reader must know.

Results go to work/code_metrics.json and are printed as a table.
"""

import ast
import io
import json
from pathlib import Path
import tokenize

from common import IMPLEMENTATIONS, WORK

MODULES = [
    "tables.py", "compare.py", "integrate.py", "pathways.py", "cli.py", "metabolism/specialise.py",
    "metabolism/cazy.py", "metabolism/evaluate.py", "methods/dbcan.py", "methods/graftm.py", "methods/kofam.py",
    "methods/deepkoala.py",
]
# Names of DataFrame/Series methods and module functions of either library.
TABLE_METHODS = {
    "read_csv", "to_csv", "write_csv", "DataFrame", "Series", "merge", "join", "groupby", "group_by", "agg",
    "explode", "pivot", "unstack", "reindex", "set_index", "reset_index", "drop_duplicates", "unique",
    "duplicated", "is_duplicated", "is_first_distinct", "isin", "is_in", "map", "replace", "replace_strict",
    "where", "when", "then", "otherwise", "fillna", "fill_null", "dropna", "drop_nulls", "notna", "isna",
    "is_null", "sort_values", "sort", "assign", "with_columns", "select", "filter", "loc", "iloc", "at",
    "to_dict", "to_dicts", "iter_rows", "itertuples", "to_numpy", "to_list", "tolist", "value_counts", "len",
    "size", "first", "last", "concat", "stack", "astype", "cast", "col", "lit", "struct", "first_distinct",
    "arg_true", "eq", "ne", "gt", "ge", "le", "lt", "str", "strip_chars", "apply", "map_elements",
}


def code_lines(source: str) -> set:
    """Line numbers holding code tokens (comments, blank lines and docstrings excluded)."""
    docstrings = set()
    for node in ast.walk(ast.parse(source)):
        if isinstance(node, (ast.Module, ast.FunctionDef, ast.AsyncFunctionDef, ast.ClassDef)):
            body = node.body
            if body and isinstance(body[0], ast.Expr) and isinstance(body[0].value, ast.Constant) \
                    and isinstance(body[0].value.value, str):
                docstrings.update(range(body[0].lineno, body[0].end_lineno + 1))
    lines = set()
    for token in tokenize.generate_tokens(io.StringIO(source).readline):
        if token.type in (tokenize.COMMENT, tokenize.NL, tokenize.NEWLINE, tokenize.INDENT, tokenize.DEDENT,
                          tokenize.ENDMARKER):
            continue
        lines.update(range(token.start[0], token.end[0] + 1))
    return lines - docstrings


def chain_length(node) -> int:
    length = 0
    while isinstance(node, ast.Call) and isinstance(node.func, ast.Attribute):
        length += 1
        node = node.func.value
        while isinstance(node, (ast.Subscript, ast.Attribute)) and not isinstance(node, ast.Call):
            node = node.value
    return length


def measure(path: Path) -> dict:
    source = path.read_text()
    tree = ast.parse(source)
    lines = code_lines(source)
    functions = [node for node in ast.walk(tree) if isinstance(node, (ast.FunctionDef, ast.AsyncFunctionDef))]
    function_sloc = [len([line for line in lines if node.lineno <= line <= node.end_lineno]) for node in functions]
    branches = sum(isinstance(node, (ast.If, ast.For, ast.While, ast.Try, ast.With, ast.BoolOp, ast.IfExp,
                                     ast.comprehension)) for node in ast.walk(tree))
    calls = [node for node in ast.walk(tree) if isinstance(node, ast.Call)]
    table_calls = sum(isinstance(node.func, ast.Attribute) and node.func.attr in TABLE_METHODS for node in calls)
    return {
        "sloc": len(lines), "functions": len(functions),
        "mean_function_sloc": round(sum(function_sloc) / len(function_sloc), 1) if function_sloc else 0,
        "max_function_sloc": max(function_sloc, default=0), "branches": branches,
        "lambdas": sum(isinstance(node, ast.Lambda) for node in ast.walk(tree)),
        "max_chain": max((chain_length(node) for node in calls), default=0),
        "dataframe_calls": table_calls,
    }


def main():
    report = {}
    for implementation in ("original", "pandas", "polars"):
        root = IMPLEMENTATIONS[implementation][0] / "kolach"
        modules = {module: measure(root / module) for module in MODULES if (root / module).is_file()}
        totals = {key: sum(values[key] for values in modules.values())
                  for key in ("sloc", "functions", "branches", "lambdas", "dataframe_calls")}
        totals["max_chain"] = max(values["max_chain"] for values in modules.values())
        report[implementation] = {"modules": modules, "totals": totals}
    WORK.mkdir(exist_ok=True)
    (WORK / "code_metrics.json").write_text(json.dumps(report, indent=2) + "\n")
    keys = ["sloc", "functions", "mean_function_sloc", "max_function_sloc", "branches", "lambdas", "max_chain",
            "dataframe_calls"]
    print(f"{'module':26} {'impl':9} " + " ".join(f"{key[:14]:>14}" for key in keys))
    for module in MODULES:
        for implementation in report:
            values = report[implementation]["modules"].get(module)
            if values:
                print(f"{module:26} {implementation:9} " + " ".join(f"{values[key]:>14}" for key in keys))
    for implementation, values in report.items():
        print(f"{'TOTAL':26} {implementation:9} " + " ".join(f"{values['totals'].get(key, ''):>14}" for key in keys))


if __name__ == "__main__":
    main()
