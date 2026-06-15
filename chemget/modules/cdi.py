"""Dedicated ChemicalDice/CDI embedding module."""

from __future__ import annotations

import pandas as pd
import typer
from rich.console import Console

from chemget.modules.embeddings import embed as _embed
from chemget.utils.logging import get_logger

logger = get_logger()


def cdi(
    input_source: str | pd.DataFrame,
    smiles_col: str = "smiles",
    output: str | None = None,
    fmt: str = "parquet",
) -> pd.DataFrame:
    """Generate ChemicalDice (CDI) embeddings.

    Requires the ``chemical_dice`` package.  If not installed, returns
    an error report.

    Parameters
    ----------
    input_source : str or pd.DataFrame
        Input molecules.
    smiles_col : str
        SMILES column.
    output : str or None
        Output file.
    fmt : str
        Output format.

    Returns
    -------
    pd.DataFrame
        CDI embeddings.
    """
    return _embed(
        input_source=input_source,
        smiles_col=smiles_col,
        model="cdi",
        output=output,
        fmt=fmt,
    )


# ── CLI registration ─────────────────────────────────────────────────────────

def register(app: typer.Typer) -> None:
    @app.command(name="cdi")
    def _cli_cdi(
        ctx: typer.Context,
        input_path: str = typer.Argument(..., help="Input file (.smi, .csv)"),
        smiles_col: str = typer.Option("smiles", "--smiles-col", help="SMILES column"),
        output: str | None = typer.Option(None, "--output", "-o", help="Output file"),
        fmt: str = typer.Option("parquet", "--format", "-f", help="Output format"),
    ):
        """Generate ChemicalDice (CDI) embeddings."""
        df = cdi(input_source=input_path, smiles_col=smiles_col, output=output, fmt=fmt)
        if fmt in ("table",) and output is None and not df.empty:
            console = Console()
            n_ok = (~df.get("failed", pd.Series([True]))).sum()
            console.print(f"[bold]CDI embeddings:[/bold] {n_ok} molecules")
            cols = [c for c in df.columns if not c.startswith("emb_")]
            console.print(df[cols].to_string(index=False))
