"""Standardized stderr logging for the Kolach CLI and workflow helpers."""
import logging
import sys

LOGGER_NAME = "kolach"


class _StderrHandler(logging.StreamHandler):
    """StreamHandler that resolves sys.stderr dynamically unless given an explicit stream."""

    def __init__(self, stream=None):
        super().__init__(stream if stream is not None else sys.stderr)
        self._explicit_stream = stream

    def emit(self, record):
        self.stream = self._explicit_stream if self._explicit_stream is not None else sys.stderr
        super().emit(record)


class _KolachFormatter(logging.Formatter):
    """Concise formatter: omits INFO prefix in normal mode, adds timestamps/modules in debug mode."""

    def __init__(self, debug: bool = False):
        self._debug = debug
        if debug:
            super().__init__("%(asctime)s [kolach] %(levelname)s %(name)s: %(message)s", datefmt="%H:%M:%S")
        else:
            super().__init__("[kolach] %(levelname)s: %(message)s")

    def format(self, record: logging.LogRecord) -> str:
        if not self._debug and record.levelno == logging.INFO:
            return f"[kolach] {record.getMessage()}"
        return super().format(record)


def get_logger(name: str = LOGGER_NAME) -> logging.Logger:
    """Return a logger under the ``kolach`` hierarchy."""
    if name == LOGGER_NAME or name.startswith(f"{LOGGER_NAME}."):
        return logging.getLogger(name)
    return logging.getLogger(f"{LOGGER_NAME}.{name}")


def configure_logging(quiet: bool = False, debug: bool = False, stream=None) -> logging.Logger:
    """Configure the ``kolach`` package logger on stderr.

    Parameters
    ----------
    quiet:
        When True (and ``debug`` is False), suppress INFO messages (level WARNING).
    debug:
        When True, emit DEBUG messages with timestamps and logger names.
    stream:
        Optional stream override (defaults to current ``sys.stderr`` dynamically).
    """
    logger = logging.getLogger(LOGGER_NAME)
    if debug:
        level = logging.DEBUG
    elif quiet:
        level = logging.WARNING
    else:
        level = logging.INFO

    logger.setLevel(level)
    logger.propagate = False

    # Replace any previously attached Kolach handler so repeated CLI calls do not duplicate lines.
    for existing in list(logger.handlers):
        if getattr(existing, "_kolach_handler", False):
            logger.removeHandler(existing)

    handler = _StderrHandler(stream=stream)
    handler._kolach_handler = True
    handler.setLevel(level)
    handler.setFormatter(_KolachFormatter(debug=debug))
    logger.addHandler(handler)
    return logger
