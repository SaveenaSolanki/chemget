"""Retrieve assay-level metadata."""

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


def assay(
    target: str = "",
    compound: str = "",
    source: str = "chembl",
    limit: int = 50,
    output: str | None = None,
    fmt: str = "table",
) -> pd.DataFrame:
    """Retrieve assay metadata.

    Parameters
    ----------
    target : str
        Target name or ChEMBL target ID.
    compound : str
        Compound ChEMBL ID.
    source : str
        Database.
    limit : int
        Max results.
    output : str or None
        Output file.
    fmt : str
        Output format.

    Returns
    -------
    pd.DataFrame
        Assay metadata.
    """
    tracker = ProvenanceTracker("assay")
    tracker.set_query(f"target={target}, compound={compound}")
    tracker.set_database_source(source)

    if source.lower() != "chembl":
        raise ValueError(f"Assay queries require source='chembl', got '{source}'")

    try:
        adapter = ChEMBLAdapter()
        records = adapter.fetch_assays(target=target, compound=compound, limit=limit)
    except ChemGetError as e:
        logger.error(f"Assay query failed: {e}")
        return pd.DataFrame()

    df = pd.DataFrame([r.model_dump() for r in records])

    if output:
        write_output(df, output, fmt=fmt)
        tracker.set_output_file(str(output))
        logger.info(f"Assay results written to {output}")

    return df


# ── CLI registration ─────────────────────────────────────────────────────────

def register(app: typer.Typer) -> None:
    @app.command(name="assay")
    def _cli_assay(
        ctx: typer.Context,
        target: str = typer.Option("", "--target", "-t", help="Target name or ChEMBL ID"),
        compound: str = typer.Option("", "--compound", "-c", help="Compound ChEMBL ID"),
        source: str = typer.Option("chembl", "--source", "-s", help="Database (chembl)"),
        limit: int = typer.Option(50, "--limit", "-l", help="Max results"),
        output: str | None = typer.Option(None, "--output", "-o", help="Output file"),
        fmt: str = typer.Option("table", "--format", "-f", help="Output format"),
    ):
        """Retrieve assay metadata."""
        df = assay(target=target, compound=compound, source=source,
                   limit=limit, output=output, fmt=fmt)
        if fmt == "table" and output is None and not df.empty:
            console = Console()
            console.print(df.to_string(index=False))
