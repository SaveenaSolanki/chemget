"""Retrieve known targets for a compound."""

from __future__ import annotations

import pandas as pd
import typer
from rich.console import Console

from chemget.db.chembl import ChEMBLAdapter
from chemget.exceptions import ChemGetError
from chemget.io.writers import write_output
from chemget.utils.logging import get_logger
from chemget.utils.provenance import ProvenanceTracker

logger = get_logger()


def target(
    compound: str,
    source: str = "chembl",
    output: str | None = None,
    fmt: str = "table",
) -> pd.DataFrame:
    """Retrieve known targets for a compound.

    Parameters
    ----------
    compound : str
        Compound name, SMILES, or ChEMBL ID.
    source : str
        Database (currently ``'chembl'`` only).
    output : str or None
        Output file.
    fmt : str
        Output format.

    Returns
    -------
    pd.DataFrame
        Known targets with metadata.
    """
    tracker = ProvenanceTracker("target")
    tracker.set_query(compound)
    tracker.set_database_source(source)

    if source.lower() != "chembl":
        raise ValueError(f"Target lookup requires source='chembl', got '{source}'")

    try:
        adapter = ChEMBLAdapter()
        records = adapter.fetch_targets(compound)
    except ChemGetError as e:
        logger.error(f"Target lookup failed: {e}")
        return pd.DataFrame()

    df = pd.DataFrame([r.model_dump() for r in records])

    if output:
        write_output(df, output, fmt=fmt)
        tracker.set_output_file(str(output))
        logger.info(f"Target results written to {output}")

    return df


# ── CLI registration ─────────────────────────────────────────────────────────

def register(app: typer.Typer) -> None:
    @app.command(name="target")
    def _cli_target(
        ctx: typer.Context,
        compound: str = typer.Argument(..., help="Compound name, SMILES, or ChEMBL ID"),
        source: str = typer.Option("chembl", "--source", "-s", help="Database (chembl)"),
        output: str | None = typer.Option(None, "--output", "-o", help="Output file"),
        fmt: str = typer.Option("table", "--format", "-f", help="Output format"),
    ):
        """Retrieve known targets for a compound."""
        df = target(compound=compound, source=source, output=output, fmt=fmt)
        if fmt == "table" and output is None and not df.empty:
            console = Console()
            console.print(df.to_string(index=False))
