"""Thin stdlib subprocess execution helper with debug logging and error diagnostics."""
from collections.abc import Mapping, Sequence
import logging
import os
import shlex
import subprocess
from typing import Any

logger = logging.getLogger(__name__)

DEFAULT_STDERR_TAIL_LINES = 20
DEFAULT_STDERR_TAIL_CHARS = 2000


def _format_stderr_tail(
    stderr: str | bytes | None,
    *,
    max_lines: int = DEFAULT_STDERR_TAIL_LINES,
    max_chars: int = DEFAULT_STDERR_TAIL_CHARS,
) -> str:
    """Return the trailing lines/characters of captured stderr, marking truncation."""
    if stderr is None:
        return ""
    text = stderr.decode("utf-8", errors="replace") if isinstance(stderr, bytes) else stderr
    text = text.strip()
    if not text:
        return ""

    lines = text.splitlines()
    truncated = False
    if len(lines) > max_lines:
        lines = lines[-max_lines:]
        truncated = True

    tail = "\n".join(lines)
    if len(tail) > max_chars:
        tail = tail[-max_chars:]
        truncated = True

    if truncated:
        return f"... (truncated)\n{tail}"
    return tail


def _stream_path(stream: Any) -> str | None:
    """Return the filesystem path of a redirected file stream, if available."""
    name = getattr(stream, "name", None)
    if isinstance(name, os.PathLike):
        return os.fspath(name)
    if isinstance(name, str) and not (name.startswith("<") and name.endswith(">")):
        return name
    return None


class ExternalCommandError(subprocess.CalledProcessError, RuntimeError):
    """Raised when an external command exits with a non-zero status."""

    def __init__(
        self,
        returncode: int,
        cmd: Sequence[str],
        *,
        output: str | bytes | None = None,
        stderr: str | bytes | None = None,
        log_path: str | os.PathLike[str] | None = None,
    ) -> None:
        super().__init__(returncode, list(cmd), output=output, stderr=stderr)
        self.log_path = os.fspath(log_path) if log_path is not None else None

    def __str__(self) -> str:
        cmd_str = shlex.join(str(part) for part in self.cmd)
        parts = [f"Command failed with exit code {self.returncode}: {cmd_str}"]
        tail = _format_stderr_tail(self.stderr)
        if tail:
            parts.append(f"stderr:\n{tail}")
        elif self.log_path:
            parts.append(f"log: {self.log_path}")
        return "\n".join(parts)


def run_command(
    cmd: Sequence[str | os.PathLike[str]],
    *,
    env: Mapping[str, str] | None = None,
    cwd: str | os.PathLike[str] | None = None,
    check: bool = True,
    capture_output: bool = False,
    stdout: Any = None,
    stderr: Any = None,
    timeout: float | None = None,
    text: bool = True,
) -> subprocess.CompletedProcess[Any]:
    """Run an external command, logging it at DEBUG level and raising ExternalCommandError on failure."""
    argv = [str(part) for part in cmd]
    logger.debug("Running command: %s", shlex.join(argv))
    result = subprocess.run(
        argv,
        env=env,
        cwd=cwd,
        check=False,
        capture_output=capture_output,
        stdout=stdout,
        stderr=stderr,
        timeout=timeout,
        text=text,
    )
    if check and result.returncode != 0:
        log_path = _stream_path(stderr)
        if log_path is None and stderr == subprocess.STDOUT:
            log_path = _stream_path(stdout)
        raise ExternalCommandError(
            result.returncode,
            argv,
            output=result.stdout,
            stderr=result.stderr,
            log_path=log_path,
        )
    return result
