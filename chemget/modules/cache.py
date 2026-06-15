"""Manage the chemget API cache."""

from __future__ import annotations

import typer

from chemget.utils.cache import cache_path as get_cache_path
from chemget.utils.cache import cache_status, clear_cache

CACHE_DESCRIPTION = "Manage the chemget API cache."


def cache(action: str = "status") -> dict:
    """Manage the chemget API cache.

    Parameters
    ----------
    action : str
        ``'status'``, ``'clear'``, or ``'path'``.

    Returns
    -------
    dict
        Cache information.
    """
    if action == "clear":
        n = clear_cache()
        return {"action": "clear", "cleared_entries": n}

    if action == "path":
        p = get_cache_path()
        return {"action": "path", "cache_dir": str(p)}

    # Default: status
    return cache_status()


# ── CLI registration ─────────────────────────────────────────────────────────

def register(app: typer.Typer) -> None:
    @app.command(name="cache")
    def _cli_cache(
        action: str = typer.Argument("status", help="Action: status, clear, path"),
    ):
        """Manage the chemget API cache."""
        result = cache(action=action)
        import json
        typer.echo(json.dumps(result, indent=2))
