"""Unit tests for kolach.utils.exec."""
import logging
import os
from pathlib import Path
import shlex
import subprocess
import sys
import tempfile
import unittest

from kolach.utils.exec import (
    DEFAULT_STDERR_TAIL_CHARS,
    DEFAULT_STDERR_TAIL_LINES,
    ExternalCommandError,
    _format_stderr_tail,
    run_command,
)


class TestRunCommand(unittest.TestCase):
    def test_success_captures_stdout_env_and_cwd(self):
        with tempfile.TemporaryDirectory() as tmp:
            tmp_path = Path(tmp).resolve()
            env = {**os.environ, "KOLACH_TEST_VAR": "ok-value"}
            result = run_command(
                [sys.executable, "-c", "import os; print(os.getcwd(), os.environ['KOLACH_TEST_VAR'])"],
                env=env,
                cwd=tmp_path,
                capture_output=True,
            )
        self.assertEqual(result.returncode, 0)
        self.assertEqual(result.stdout.strip(), f"{tmp_path} ok-value")

    def test_accepts_pathlike_arguments_and_binary_output(self):
        with tempfile.TemporaryDirectory() as tmp:
            script = Path(tmp) / "hello.py"
            script.write_text("print('hi')\n", encoding="utf-8")
            result = run_command([sys.executable, script], capture_output=True, text=False)
        self.assertEqual(result.returncode, 0)
        self.assertEqual(result.stdout.strip(), b"hi")

    def test_check_false_returns_nonzero_without_raising(self):
        result = run_command(
            [sys.executable, "-c", "import sys; sys.stderr.write('oops\\n'); raise SystemExit(7)"],
            check=False,
            capture_output=True,
        )
        self.assertEqual(result.returncode, 7)
        self.assertIn("oops", result.stderr)

    def test_debug_logging_records_shell_quoted_command(self):
        cmd = [sys.executable, "-c", "print('hello world')"]
        with self.assertLogs("kolach.utils.exec", level=logging.DEBUG) as logs:
            run_command(cmd, capture_output=True)
        expected = shlex.join(cmd)
        self.assertTrue(any(expected in message for message in logs.output), logs.output)

    def test_nonzero_exit_raises_external_command_error_with_stderr(self):
        cmd = [sys.executable, "-c", "import sys; sys.stderr.write('boom details\\n'); raise SystemExit(3)"]
        with self.assertRaises(ExternalCommandError) as ctx:
            run_command(cmd, capture_output=True)
        err = ctx.exception
        self.assertIsInstance(err, subprocess.CalledProcessError)
        self.assertIsInstance(err, RuntimeError)
        self.assertEqual(err.returncode, 3)
        self.assertIsNone(err.log_path)
        message = str(err)
        self.assertIn("exit code 3", message)
        self.assertIn(shlex.join(cmd), message)
        self.assertIn("boom details", message)

    def test_nonzero_exit_formats_bytes_stderr(self):
        cmd = [sys.executable, "-c", "import sys; sys.stderr.buffer.write(b'binary err\\n'); raise SystemExit(2)"]
        with self.assertRaises(ExternalCommandError) as ctx:
            run_command(cmd, capture_output=True, text=False)
        self.assertIn("binary err", str(ctx.exception))

    def test_nonzero_exit_without_captured_stderr_omits_stderr_section(self):
        cmd = [sys.executable, "-c", "raise SystemExit(4)"]
        with self.assertRaises(ExternalCommandError) as ctx:
            run_command(cmd)
        message = str(ctx.exception)
        self.assertIn("exit code 4", message)
        self.assertNotIn("stderr:", message)
        self.assertNotIn("log:", message)

    def test_nonzero_exit_reports_redirected_log_file(self):
        with tempfile.TemporaryDirectory() as tmp:
            log_path = Path(tmp) / "tool.log"
            with open(log_path, "w", encoding="utf-8") as handle:
                with self.assertRaises(ExternalCommandError) as ctx:
                    run_command(
                        [sys.executable, "-c", "print('logged failure'); raise SystemExit(5)"],
                        stdout=handle,
                        stderr=subprocess.STDOUT,
                    )
            self.assertEqual(ctx.exception.log_path, str(log_path))
            self.assertIn(f"log: {log_path}", str(ctx.exception))

            err_log = Path(tmp) / "stderr.log"
            with open(err_log, "w", encoding="utf-8") as handle:
                with self.assertRaises(ExternalCommandError) as ctx:
                    run_command([sys.executable, "-c", "raise SystemExit(6)"], stderr=handle)
            self.assertEqual(ctx.exception.log_path, str(err_log))
            self.assertIn(f"log: {err_log}", str(ctx.exception))

            out_only = Path(tmp) / "data.tsv"
            with open(out_only, "w", encoding="utf-8") as handle:
                with self.assertRaises(ExternalCommandError) as ctx:
                    run_command([sys.executable, "-c", "raise SystemExit(8)"], stdout=handle)
            self.assertIsNone(ctx.exception.log_path)
            self.assertNotIn("log:", str(ctx.exception))

    def test_stderr_tail_truncates_by_lines_and_chars(self):
        total_lines = DEFAULT_STDERR_TAIL_LINES + 15
        many_lines = "\n".join(f"line-{i}" for i in range(total_lines))
        tail = _format_stderr_tail(many_lines)
        self.assertTrue(tail.startswith("... (truncated)\n"))
        self.assertNotIn("line-0\n", tail)
        self.assertIn(f"line-{total_lines - 1}", tail)
        self.assertEqual(len(tail.splitlines()), DEFAULT_STDERR_TAIL_LINES + 1)

        huge_line = "X" * 500 + "B" * (DEFAULT_STDERR_TAIL_CHARS + 100) + "TAIL_END"
        char_tail = _format_stderr_tail(huge_line)
        self.assertTrue(char_tail.startswith("... (truncated)\n"))
        self.assertTrue(char_tail.endswith("TAIL_END"))
        self.assertNotIn("X", char_tail)
        self.assertEqual(len(char_tail.split("\n", 1)[1]), DEFAULT_STDERR_TAIL_CHARS)

        # End-to-end check through run_command
        script = f"import sys; sys.stderr.write('\\n'.join(f'err-{{i}}' for i in range({total_lines}))); raise SystemExit(1)"
        with self.assertRaises(ExternalCommandError) as ctx:
            run_command([sys.executable, "-c", script], capture_output=True)
        message = str(ctx.exception)
        self.assertIn("... (truncated)", message)
        self.assertIn(f"err-{total_lines - 1}", message)
        self.assertNotIn("err-0\n", message)

    def test_timeout_raises_timeout_expired(self):
        with self.assertRaises(subprocess.TimeoutExpired):
            run_command(
                [sys.executable, "-c", "import time; time.sleep(5)"],
                timeout=0.05,
                capture_output=True,
            )


if __name__ == "__main__":
    unittest.main()
