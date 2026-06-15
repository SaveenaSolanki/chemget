"""Logging utilities for chemget."""

from __future__ import annotations

import logging
import sys

_LOGGER: logging.Logger | None = None


def get_logger(name: str = "chemget") -> logging.Logger:
    """Return the global chemget logger."""
    global _LOGGER
    if _LOGGER is None:
        _LOGGER = logging.getLogger(name)
        _LOGGER.setLevel(logging.INFO)
        handler = logging.StreamHandler(sys.stderr)
        handler.setFormatter(logging.Formatter(
            "[%(name)s] %(levelname)s: %(message)s"
        ))
        _LOGGER.addHandler(handler)
    return _LOGGER


def set_verbosity(level: str | int) -> None:
    """Set the verbosity level of the global logger."""
    logger = get_logger()
    if isinstance(level, str):
        level = getattr(logging, level.upper(), logging.INFO)
    logger.setLevel(level)
