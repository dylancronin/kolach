"""docs/cli-reference.md must match what scripts/generate_cli_docs.py renders."""
import importlib.util
from pathlib import Path
import unittest

ROOT = Path(__file__).resolve().parents[1]


class TestCliReference(unittest.TestCase):
    def test_cli_reference_is_current(self):
        spec = importlib.util.spec_from_file_location("generate_cli_docs", ROOT / "scripts" / "generate_cli_docs.py")
        module = importlib.util.module_from_spec(spec)
        spec.loader.exec_module(module)
        expected = module.render_cli_docs(module._load_build_parser()())
        actual = (ROOT / "docs" / "cli-reference.md").read_text(encoding="utf-8")
        self.assertEqual(
            actual, expected,
            "docs/cli-reference.md is out of date; run `PYTHONPATH=src python scripts/generate_cli_docs.py`")


if __name__ == "__main__":
    unittest.main()
