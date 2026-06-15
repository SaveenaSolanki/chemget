"""Return molecule-level metadata for a query."""

from __future__ import annotations

import pandas as pd
import typer
from rich.console import Console

from chemget.db.chembl import ChEMBLAdapter
from chemget.db.pubchem import PubChemAdapter
from chemget.exceptions import ChemGetError
from chemget.io.writers import write_output
from chemget.utils.logging import get_logger
from chemget.utils.provenance import ProvenanceTracker

logger = get_logger()


def info(
    query: str,
    source: str = "pubchem",
    output: str | None = None,
    fmt: str = "table",
) -> pd.DataFrame:
    """Return comprehensive metadata for a molecule query.

    Parameters
    ----------
    query : str
        Molecule name, SMILES, PubChem CID, or ChEMBL ID.
    source : str
        Database: ``'pubchem'`` or ``'chembl'``.
    output : str or None
        Path to write output file.
    fmt : str
        Output format.

    Returns
    -------
    pd.DataFrame
        Molecule metadata with a single row.
    """
    tracker = ProvenanceTracker("info")
    tracker.set_query(query)
    tracker.set_database_source(source)

    try:
        if source.lower() == "pubchem":
            adapter = PubChemAdapter()
            record = adapter.info(query)
        elif source.lower() == "chembl":
            adapter = ChEMBLAdapter()
            record = adapter.info(query)
        else:
            raise ValueError(f"Unknown source: {source}")
    except ChemGetError as e:
        logger.error(f"Info lookup failed: {e}")
        return pd.DataFrame()

    if record is None:
        logger.warning(f"No information found for '{query}' in {source}")
        return pd.DataFrame()

    df = pd.DataFrame([record.model_dump()])

    if output:
        write_output(df, output, fmt=fmt)
        tracker.set_output_file(str(output))
        logger.info(f"Results written to {output}")

    return df


# ── CLI registration ─────────────────────────────────────────────────────────

def register(app: typer.Typer) -> None:
    @app.command(name="info")
    def _cli_info(
        ctx: typer.Context,
        query: str = typer.Argument(..., help="Molecule name, SMILES, or ID"),
        source: str = typer.Option("pubchem", "--source", "-s", help="Database: pubchem or chembl"),
        output: str | None = typer.Option(None, "--output", "-o", help="Output file"),
        fmt: str = typer.Option("table", "--format", "-f", help="Output format"),
    ):
        """Return molecule metadata (name, SMILES, descriptors, etc.)."""
        df = info(query=query, source=source, output=output, fmt=fmt)
        if output is None and not df.empty:
            console = Console()
            console.print(df.to_string(index=False))
