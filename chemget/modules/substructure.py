"""Substructure search using SMARTS patterns."""

from __future__ import annotations

import pandas as pd
import typer
from rich.console import Console

from chemget.io.readers import read_file
from chemget.io.writers import write_output
from chemget.utils.logging import get_logger
from chemget.utils.provenance import ProvenanceTracker
from chemget.utils.smiles import mol_from_smiles

logger = get_logger()


def substructure(
    pattern: str,
    against: str | pd.DataFrame,
    smiles_col: str = "smiles",
    output: str | None = None,
    fmt: str = "table",
) -> pd.DataFrame:
    """Search for molecules containing a SMARTS substructure.

    Parameters
    ----------
    pattern : str
        SMARTS pattern or SMILES to search for.
    against : str or pd.DataFrame
        Library to search against.
    smiles_col : str
        SMILES column.
    output : str or None
        Output file.
    fmt : str
        Output format.

    Returns
    -------
    pd.DataFrame
        Matching molecules with matched atom indices.
    """
    from rdkit import Chem

    tracker = ProvenanceTracker("substructure")
    tracker.set_options(pattern=pattern)

    pat_mol = Chem.MolFromSmarts(pattern)
    if pat_mol is None:
        # Try as SMILES
        pat_mol = Chem.MolFromSmiles(pattern)
        if pat_mol is None:
            raise ValueError(f"Invalid pattern: '{pattern}' is neither a valid SMARTS nor SMILES")
        # Convert to SMARTS for matching
        pat_smarts = Chem.MolToSmarts(pat_mol)
        pat_mol = Chem.MolFromSmarts(pat_smarts)

    if isinstance(against, pd.DataFrame):
        df = against
    else:
        df = read_file(against, smiles_col=smiles_col)

    rows = []
    for _, row in df.iterrows():
        smiles = str(row.get(smiles_col, ""))
        mol = mol_from_smiles(smiles)
        if mol is None:
            continue
        matches = mol.GetSubstructMatches(pat_mol)
        if matches:
            atoms_str = ";".join(",".join(str(a) for a in m) for m in matches)
            rows.append({
                "smiles": smiles,
                "name": str(row.get("name", "")),
                "match_count": len(matches),
                "matched_atoms": atoms_str,
            })

    result = pd.DataFrame(rows)

    if output:
        write_output(result, output, fmt=fmt)
        tracker.set_output_file(str(output))
        logger.info(f"Substructure results written to {output}")

    return result


# ── CLI registration ─────────────────────────────────────────────────────────

def register(app: typer.Typer) -> None:
    @app.command(name="substructure")
    def _cli_substructure(
        ctx: typer.Context,
        pattern: str = typer.Argument(..., help="SMARTS pattern or SMILES"),
        against: str = typer.Option(..., "--against", "-a", help="Library file"),
        smiles_col: str = typer.Option("smiles", "--smiles-col", help="SMILES column"),
        output: str | None = typer.Option(None, "--output", "-o", help="Output file"),
        fmt: str = typer.Option("table", "--format", "-f", help="Output format"),
    ):
        """Search for SMARTS substructure patterns."""
        df = substructure(pattern=pattern, against=against, smiles_col=smiles_col,
                          output=output, fmt=fmt)
        if fmt == "table" and output is None and not df.empty:
            console = Console()
            console.print(f"[bold]{len(df)} matches[/bold] found")
            console.print(df.to_string(index=False))
