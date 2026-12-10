"""Unit tests for kolach.utils.logging."""
import contextlib
import io
import logging
import unittest

from kolach.utils.logging import LOGGER_NAME, configure_logging, get_logger


class TestLogging(unittest.TestCase):
    def tearDown(self):
        configure_logging(quiet=False, debug=False)

    def test_default_level_formats_info_and_warnings(self):
        buf = io.StringIO()
        configure_logging(stream=buf)
        log = get_logger("kolach.test")
        log.debug("hidden debug")
        log.info("hello world")
        log.warning("careful now")
        output = buf.getvalue()
        self.assertNotIn("hidden debug", output)
        self.assertIn("[kolach] hello world\n", output)
        self.assertIn("[kolach] WARNING: careful now\n", output)

    def test_quiet_suppresses_info_but_keeps_warnings(self):
        buf = io.StringIO()
        configure_logging(quiet=True, stream=buf)
        log = get_logger("kolach.test")
        log.info("suppressed")
        log.warning("kept warning")
        output = buf.getvalue()
        self.assertNotIn("suppressed", output)
        self.assertIn("[kolach] WARNING: kept warning\n", output)

    def test_debug_enables_debug_and_includes_logger_name(self):
        buf = io.StringIO()
        configure_logging(debug=True, stream=buf)
        log = get_logger("submod")
        log.debug("trace details")
        output = buf.getvalue()
        self.assertIn("DEBUG", output)
        self.assertIn("kolach.submod", output)
        self.assertIn("trace details", output)

    def test_reconfigure_does_not_duplicate_handlers(self):
        buf = io.StringIO()
        configure_logging(stream=buf)
        configure_logging(stream=buf)
        configure_logging(stream=buf)
        logger = logging.getLogger(LOGGER_NAME)
        kolach_handlers = [h for h in logger.handlers if getattr(h, "_kolach_handler", False)]
        self.assertEqual(len(kolach_handlers), 1)
        get_logger("kolach.dup").info("once")
        self.assertEqual(buf.getvalue().count("once"), 1)

    def test_dynamic_stderr_follows_redirect_stderr(self):
        configure_logging()
        with contextlib.redirect_stderr(io.StringIO()) as err:
            get_logger("kolach.dyn").info("captured dynamically")
        self.assertIn("[kolach] captured dynamically", err.getvalue())


if __name__ == "__main__":
    unittest.main()
