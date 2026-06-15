"""Caching utilities for chemget database API calls."""

from __future__ import annotations

from pathlib import Path

import requests_cache

from chemget.config import get_config


def get_cache_session(
    cache_name: str = "chemget_cache",
    **kwargs,
) -> requests_cache.CachedSession:
    """Return a requests-cache session configured from chemget settings."""
    cfg = get_config()
    if not cfg.cache_enabled:
        return requests_cache.CachedSession(cache_name, disabled=True)

    cache_dir = Path(cfg.cache_dir)
    cache_dir.mkdir(parents=True, exist_ok=True)
    db_path = str(cache_dir / cache_name)

    return requests_cache.CachedSession(
        db_path,
        backend="sqlite",
        expire_after=kwargs.get("expire_after", cfg.cache_expire_after),
        allowable_methods=("GET", "POST"),
    )


def clear_cache() -> int:
    """Clear all cached API responses and return number of cleared entries."""
    session = get_cache_session()
    n = len(session.cache.urls)
    session.cache.clear()
    return n


def cache_status() -> dict:
    """Return statistics about the current cache."""
    cfg = get_config()
    cache_dir = Path(cfg.cache_dir)
    db_path = cache_dir / "chemget_cache.sqlite"

    stats = {
        "enabled": cfg.cache_enabled,
        "dir": str(cache_dir),
        "db_exists": db_path.exists(),
        "expire_after_seconds": cfg.cache_expire_after,
    }

    if db_path.exists():
        stats["db_size_mb"] = round(db_path.stat().st_size / (1024 * 1024), 2)
    else:
        stats["db_size_mb"] = 0.0

    try:
        session = get_cache_session()
        stats["cached_urls"] = len(session.cache.urls)
        stats["cached_responses"] = len(session.cache.responses)
    except Exception:
        stats["cached_urls"] = 0
        stats["cached_responses"] = 0

    return stats


def cache_path() -> Path:
    """Return the cache directory path."""
    cfg = get_config()
    return Path(cfg.cache_dir)
