"""Provenance tracking and reporting."""

from __future__ import annotations

from pathlib import Path

import typer

from chemget.utils.logging import get_logger
from chemget.utils.provenance import ProvenanceTracker

logger = get_logger()


def provenance(
    module: str = "",
    output: str | None = None,
    fmt: str = "json",
) -> str:
    """Generate a provenance record for a chemget module.

    Parameters
    ----------
    module : str
        Module name to record provenance for.
    output : str or None
        Output file.
    fmt : str
        Output format (``json``).

    Returns
    -------
    str
        Provenance JSON.
    """
    tracker = ProvenanceTracker(module or "chemget")
    tracker.set_query(f"module={module}")

    prov = tracker.to_json()

    if output:
        Path(output).parent.mkdir(parents=True, exist_ok=True)
        with open(output, "w") as f:
            f.write(prov)
        logger.info(f"Provenance written to {output}")

    return prov


# ── CLI registration ─────────────────────────────────────────────────────────

def register(app: typer.Typer) -> None:
    @app.command(name="provenance")
    def _cli_provenance(
        module: str = typer.Option("", "--module", "-m", help="Module name"),
        output: str | None = typer.Option(None, "--output", "-o", help="Output file"),
        fmt: str = typer.Option("json", "--format", "-f", help="Output format"),
    ):
        """Track and report provenance for module outputs."""
        result = provenance(module=module, output=output, fmt=fmt)
        if output is None:
            typer.echo(result)
