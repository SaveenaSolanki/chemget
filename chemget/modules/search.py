"""Search for molecules by name, SMILES, or identifier."""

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


def search(
    query: str,
    source: str = "pubchem",
    limit: int = 20,
    output: str | None = None,
    fmt: str = "table",
    **kwargs,
) -> pd.DataFrame:
    """Search for molecules by name, SMILES, or identifier.

    Parameters
    ----------
    query : str
        Molecule name, SMILES, InChIKey, PubChem CID, or ChEMBL ID.
    source : str
        Database to search: ``'pubchem'`` or ``'chembl'``.
    limit : int
        Maximum number of results (only relevant for ChEMBL).
    output : str or None
        Path to write output file.
    fmt : str
        Output format (table, csv, tsv, json, parquet).

    Returns
    -------
    pd.DataFrame
        Normalised search results with columns defined by ``MoleculeRecord``.
    """
    tracker = ProvenanceTracker("search")
    tracker.set_query(query)
    tracker.set_database_source(source)

    try:
        if source.lower() == "pubchem":
            adapter = PubChemAdapter()
            records = adapter.search(query, limit=limit)
        elif source.lower() == "chembl":
            adapter = ChEMBLAdapter()
            records = adapter.search(query, limit=limit)
        else:
            raise ValueError(f"Unknown source: {source}. Use 'pubchem' or 'chembl'.")
    except ChemGetError as e:
        logger.error(f"Search failed: {e}")
        return pd.DataFrame()

    df = pd.DataFrame([r.model_dump() for r in records])

    if output:
        write_output(df, output, fmt=fmt)
        tracker.set_output_file(str(output))
        tracker.set_output_format(fmt)
        logger.info(f"Results written to {output}")

    return df


# ── CLI registration ─────────────────────────────────────────────────────────

def register(app: typer.Typer) -> None:
    @app.command(name="search")
    def _cli_search(
        ctx: typer.Context,
        query: str = typer.Argument(..., help="Molecule name, SMILES, InChIKey, or ID"),
        source: str = typer.Option("pubchem", "--source", "-s", help="Database source: pubchem or chembl"),
        limit: int = typer.Option(20, "--limit", "-l", help="Max results"),
        output: str | None = typer.Option(None, "--output", "-o", help="Output file path"),
        fmt: str = typer.Option("table", "--format", "-f", help="Output format"),
    ):
        """Search for molecules by name, SMILES, or identifier."""
        df = search(
            query=query,
            source=source,
            limit=limit,
            output=output,
            fmt=fmt,
        )
        if not ctx.parent.params.get("quiet") and output is None:
            console = Console()
            if df.empty:
                console.print("[yellow]No results found.[/yellow]")
            else:
                console.print(df.to_string(index=False))
