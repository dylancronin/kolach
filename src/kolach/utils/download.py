"""Shared atomic HTTP download helper with transient-error retry and backoff."""
from collections.abc import Callable
import hashlib
from http.client import IncompleteRead
import os
from pathlib import Path
import re
import socket
import tempfile
import time
from typing import Optional, Union
from urllib.error import HTTPError, URLError
from urllib.request import Request, urlopen

TRANSIENT_HTTP_STATUS = frozenset({429, 500, 502, 503, 504})
MAX_RETRY_AFTER = 60.0


def set_default_permissions(path: Union[str, Path]) -> None:
    """Give a mkstemp file (created 0600) the mode a normal write would get under the umask.

    Shared database directories must stay readable by the group. The umask is
    read from /proc where possible: setting it to read it is process-wide and
    briefly affects files other threads create.
    """
    try:
        status = Path("/proc/self/status").read_text()
        umask = int(re.search(r"^Umask:\s*([0-7]+)$", status, re.MULTILINE).group(1), 8)
    except (OSError, AttributeError):
        umask = os.umask(0)
        os.umask(umask)
    os.chmod(path, 0o666 & ~umask)


def _is_transient_error(exc: BaseException) -> bool:
    """Return True for transient HTTP status codes (429/5xx) and network/timeout errors."""
    if isinstance(exc, HTTPError):
        return exc.code in TRANSIENT_HTTP_STATUS
    if isinstance(exc, URLError):
        # Retry only timeouts, dropped connections and temporary DNS failures;
        # SSL errors, unknown hosts and other permanent reasons fail at once.
        reason = exc.reason
        if isinstance(reason, socket.gaierror):
            return reason.errno == socket.EAI_AGAIN
        return isinstance(reason, (TimeoutError, ConnectionError, IncompleteRead))
    return isinstance(exc, (TimeoutError, ConnectionError, IncompleteRead))


def _retry_delay(exc: BaseException, attempt: int, backoff: float) -> float:
    """Exponential backoff delay, honoring numeric Retry-After headers when present."""
    if isinstance(exc, HTTPError) and exc.headers:
        retry_after = exc.headers.get("Retry-After")
        if retry_after is not None:
            try:
                seconds = float(retry_after)
                if seconds >= 0:
                    return min(seconds, MAX_RETRY_AFTER)
            except ValueError:
                pass
    return backoff * (2 ** attempt)


def download_atomic(
    source: Union[str, Request],
    destination: Union[str, Path],
    validate: Optional[Callable[[Path], None]] = None,
    timeout: float = 180,
    retries: int = 3,
    backoff: float = 1.0,
) -> str:
    """Stream `source` into `destination` and return the payload's SHA256 hex digest.

    Data goes to a uniquely named temporary sibling file that replaces the
    destination only after the transfer completes (and `validate`, if given,
    accepts it), so an interrupted or concurrent download never leaves a
    truncated file in place.

    Transient HTTP errors (429, 500, 502, 503, 504) and network/timeout errors
    (URLError, TimeoutError, ConnectionError, IncompleteRead) are retried up to
    `retries` times with exponential backoff (`backoff * 2**attempt`).
    """
    if retries < 0:
        raise ValueError(f"retries must be non-negative, got {retries}")
    if backoff < 0:
        raise ValueError(f"backoff must be non-negative, got {backoff}")

    destination = Path(destination)
    for attempt in range(retries + 1):
        digest = hashlib.sha256()
        fd, temp_name = tempfile.mkstemp(
            prefix=f".{destination.name}.", suffix=".part", dir=destination.parent
        )
        temp_path = Path(temp_name)
        try:
            with os.fdopen(fd, "wb") as out, urlopen(source, timeout=timeout) as response:
                while block := response.read(1024 * 1024):
                    out.write(block)
                    digest.update(block)
            if validate is not None:
                validate(temp_path)
            set_default_permissions(temp_path)
            temp_path.replace(destination)
            return digest.hexdigest()
        except Exception as exc:
            if attempt < retries and _is_transient_error(exc):
                time.sleep(_retry_delay(exc, attempt, backoff))
                continue
            raise
        finally:
            temp_path.unlink(missing_ok=True)
    raise AssertionError("unreachable")  # pragma: no cover
