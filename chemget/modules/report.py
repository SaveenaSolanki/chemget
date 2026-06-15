"""Generate molecule/library reports."""

from __future__ import annotations

import pandas as pd
import typer
from rich.console import Console

from chemget.utils.logging import get_logger
from chemget.utils.provenance import ProvenanceTracker

logger = get_logger()


def report(
    query: str,
    full: bool = False,
    output: str | None = None,
    fmt: str = "markdown",
) -> str:
    """Generate a molecular report.

    Parameters
    ----------
    query : str
        Molecule name, SMILES, or ID.
    full : bool
        Generate a full report (includes ADMET, targets, similar molecules).
    output : str or None
        Output file path.
    fmt : str
        Output format (``markdown``, ``html``).

    Returns
    -------
    str
        Report text.
    """
    from chemget.modules.descriptors import descriptors as _descriptors
    from chemget.modules.search import search as _search

    tracker = ProvenanceTracker("report")
    tracker.set_query(query)
    tracker.set_options(full=full)

    lines = []
    lines.append(f"# ChemGet Report: {query}")
    lines.append("")

    # Basic info
    lines.append("## Molecule Information")
    lines.append("")
    try:
        info_df = _search(query)
        if not info_df.empty:
            lines.append(info_df.to_string(index=False))
            lines.append("")
    except Exception as e:
        lines.append(f"*Search failed:* {e}")
        lines.append("")

    # Descriptors
    lines.append("## Descriptors")
    lines.append("")
    try:
        desc_df = _descriptors(pd.DataFrame([{"smiles": query}]), kind="rdkit")
        if not desc_df.empty:
            lines.append(desc_df.to_string(index=False))
            lines.append("")
    except Exception as e:
        lines.append(f"*Descriptors failed:* {e}")
        lines.append("")

    if full:
        lines.append("## Drug-Likeness")
        lines.append("")
        try:
            from chemget.modules.druglike import druglike as _druglike
            dl_df = _druglike(pd.DataFrame([{"smiles": query}]))
            if not dl_df.empty:
                lines.append(dl_df.to_string(index=False))
                lines.append("")
        except Exception as e:
            lines.append(f"*Drug-likeness failed:* {e}")
            lines.append("")

        lines.append("## ADMET Predictions")
        lines.append("")
        try:
            from chemget.modules.admet import admet as _admet
            admet_df = _admet(pd.DataFrame([{"smiles": query}]))
            if not admet_df.empty:
                lines.append(admet_df.to_string(index=False))
                lines.append("")
        except Exception as e:
            lines.append(f"*ADMET failed:* {e}")
            lines.append("")

    report_text = "\n".join(lines)

    if output:
        with open(output, "w") as f:
            f.write(report_text)
        tracker.set_output_file(output)
        logger.info(f"Report written to {output}")

    return report_text


# ── CLI registration ─────────────────────────────────────────────────────────

def register(app: typer.Typer) -> None:
    @app.command(name="report")
    def _cli_report(
        query: str = typer.Argument(..., help="Molecule name, SMILES, or ID"),
        full: bool = typer.Option(False, "--full", "-f", help="Generate full report"),
        output: str | None = typer.Option(None, "--output", "-o", help="Output file"),
        fmt: str = typer.Option("markdown", "--format", help="Output format"),
    ):
        """Generate a molecular report."""
        text = report(query=query, full=full, output=output, fmt=fmt)
        if output is None:
            console = Console()
            console.print(text)
