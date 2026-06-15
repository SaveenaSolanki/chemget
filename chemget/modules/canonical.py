"""Canonicalize SMILES strings."""

from __future__ import annotations

import pandas as pd
import typer
from rich.console import Console

from chemget.io.readers import iter_smiles_from_input
from chemget.io.writers import write_output
from chemget.utils.logging import get_logger
from chemget.utils.provenance import ProvenanceTracker
from chemget.utils.smiles import canonicalize_smiles

logger = get_logger()


def canonical(
    input_source: str | pd.DataFrame,
    smiles_col: str = "smiles",
    isomeric: bool = True,
    output: str | None = None,
    fmt: str = "table",
) -> pd.DataFrame:
    """Canonicalize SMILES strings.

    Parameters
    ----------
    input_source : str or pd.DataFrame
        Path to molecule file or DataFrame.
    smiles_col : str
        SMILES column name.
    isomeric : bool
        Whether to produce isomeric SMILES.
    output : str or None
        Output file path.
    fmt : str
        Output format.

    Returns
    -------
    pd.DataFrame
        Canonicalization results including canonical SMILES, InChIKey.
    """
    tracker = ProvenanceTracker("canonical")
    if isinstance(input_source, str):
        tracker.set_input_file(input_source)
    tracker.set_options(isomeric=isomeric)

    rows = []
    for smiles, name in iter_smiles_from_input(input_source, smiles_col):
        canon_smi, inchikey, valid = canonicalize_smiles(smiles, isomeric=isomeric)
        rows.append({
            "input_smiles": smiles,
            "name": name,
            "canonical_smiles": canon_smi,
            "isomeric_smiles": canon_smi if isomeric else "",
            "inchikey": inchikey,
            "valid": valid,
            "error_reason": "" if valid else "Invalid SMILES",
        })

    df = pd.DataFrame(rows)

    if output:
        write_output(df, output, fmt=fmt)
        tracker.set_output_file(str(output))
        logger.info(f"Canonicalization results written to {output}")

    return df


# ── CLI registration ─────────────────────────────────────────────────────────

def register(app: typer.Typer) -> None:
    @app.command(name="canonical")
    def _cli_canonical(
        ctx: typer.Context,
        input_path: str = typer.Argument(..., help="Input file (.smi, .csv, .sdf)"),
        smiles_col: str = typer.Option("smiles", "--smiles-col", help="SMILES column"),
        isomeric: bool = typer.Option(True, "--isomeric/--no-isomeric", help="Use isomeric SMILES"),
        output: str | None = typer.Option(None, "--output", "-o", help="Output file"),
        fmt: str = typer.Option("table", "--format", "-f", help="Output format"),
    ):
        """Canonicalize SMILES strings."""
        df = canonical(
            input_source=input_path, smiles_col=smiles_col,
            isomeric=isomeric, output=output, fmt=fmt,
        )
        if fmt == "table" and output is None:
            console = Console()
            console.print(df.to_string(index=False))
