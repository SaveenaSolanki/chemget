"""Validate molecular structures."""

from __future__ import annotations

import pandas as pd
import typer
from rich.console import Console

from chemget.io.readers import iter_smiles_from_input
from chemget.io.writers import write_output
from chemget.utils.logging import get_logger
from chemget.utils.provenance import ProvenanceTracker
from chemget.utils.smiles import mol_from_smiles, validate_smiles

logger = get_logger()


def validate(
    input_source: str | pd.DataFrame,
    smiles_col: str = "smiles",
    output: str | None = None,
    fmt: str = "table",
) -> pd.DataFrame:
    """Check whether molecules are chemically valid.

    Parameters
    ----------
    input_source : str or pd.DataFrame
        Path to molecule file or DataFrame with SMILES.
    smiles_col : str
        Column name for SMILES (CSV input).
    output : str or None
        Output file path.
    fmt : str
        Output format.

    Returns
    -------
    pd.DataFrame
        Validation results with columns: input_smiles, is_valid, error_reason,
        parsed_atom_count, parsed_bond_count, sanitized.
    """
    tracker = ProvenanceTracker("validate")
    if isinstance(input_source, str):
        tracker.set_input_file(input_source)

    rows = []
    for smiles, name in iter_smiles_from_input(input_source, smiles_col):
        is_valid, reason = validate_smiles(smiles)
        mol = mol_from_smiles(smiles)
        rows.append({
            "input_smiles": smiles,
            "name": name,
            "is_valid": is_valid,
            "error_reason": reason,
            "parsed_atom_count": mol.GetNumAtoms() if mol else 0,
            "parsed_bond_count": mol.GetNumBonds() if mol else 0,
            "sanitized": is_valid,
        })

    df = pd.DataFrame(rows)

    if output:
        write_output(df, output, fmt=fmt)
        tracker.set_output_file(str(output))
        logger.info(f"Validation results written to {output}")

    return df


# ── CLI registration ─────────────────────────────────────────────────────────

def register(app: typer.Typer) -> None:
    @app.command(name="validate")
    def _cli_validate(
        ctx: typer.Context,
        input_path: str = typer.Argument(..., help="Input file (.smi, .csv, .sdf)"),
        smiles_col: str = typer.Option("smiles", "--smiles-col", help="SMILES column"),
        output: str | None = typer.Option(None, "--output", "-o", help="Output file"),
        fmt: str = typer.Option("table", "--format", "-f", help="Output format"),
    ):
        """Check whether molecules are chemically valid."""
        df = validate(input_source=input_path, smiles_col=smiles_col, output=output, fmt=fmt)
        if fmt == "table" and output is None:
            console = Console()
            valid_count = df["is_valid"].sum()
            console.print(f"[bold]Validation complete:[/bold] {valid_count}/{len(df)} valid")
            console.print(df.to_string(index=False))
