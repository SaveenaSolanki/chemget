"""Extract Bemis-Murcko scaffolds."""

from __future__ import annotations

from collections import Counter

import pandas as pd
import typer
from rich.console import Console

from chemget.io.readers import iter_smiles_from_input
from chemget.io.writers import write_output
from chemget.utils.logging import get_logger
from chemget.utils.provenance import ProvenanceTracker
from chemget.utils.smiles import mol_from_smiles

logger = get_logger()


def scaffold(
    input_source: str | pd.DataFrame,
    smiles_col: str = "smiles",
    summary: bool = False,
    output: str | None = None,
    fmt: str = "table",
) -> pd.DataFrame:
    """Extract Bemis-Murcko scaffolds from molecules.

    Parameters
    ----------
    input_source : str or pd.DataFrame
        Path to molecule file or DataFrame.
    smiles_col : str
        SMILES column name.
    summary : bool
        If True, return a scaffold frequency summary instead of per-molecule data.
    output : str or None
        Output file path.
    fmt : str
        Output format.

    Returns
    -------
    pd.DataFrame
        Scaffold information for each molecule, or scaffold frequency summary.
    """
    from rdkit import Chem
    from rdkit.Chem.Scaffolds.MurckoScaffold import GetScaffoldForMol

    tracker = ProvenanceTracker("scaffold")
    if isinstance(input_source, str):
        tracker.set_input_file(input_source)

    rows = []
    for smiles, name in iter_smiles_from_input(input_source, smiles_col):
        mol = mol_from_smiles(smiles)
        if mol is None:
            rows.append({
                "molecule_id": name,
                "canonical_smiles": smiles,
                "murcko_scaffold": "",
                "scaffold_inchikey": "",
                "valid": False,
            })
            continue

        try:
            murcko = GetScaffoldForMol(mol)
            if murcko is None:
                rows.append({
                    "molecule_id": name,
                    "canonical_smiles": smiles,
                    "murcko_scaffold": "",
                    "scaffold_inchikey": "",
                    "valid": False,
                })
                continue
            murcko_smi = Chem.MolToSmiles(murcko, canonical=True, isomericSmiles=False)
            murcko_inchikey = Chem.MolToInchiKey(murcko) if murcko.GetNumAtoms() > 0 else ""
            rows.append({
                "molecule_id": name,
                "canonical_smiles": smiles,
                "murcko_scaffold": murcko_smi,
                "scaffold_inchikey": murcko_inchikey,
                "valid": True,
            })
        except Exception as e:
            rows.append({
                "molecule_id": name,
                "canonical_smiles": smiles,
                "murcko_scaffold": "",
                "scaffold_inchikey": "",
                "valid": False,
                "error": str(e),
            })

    df = pd.DataFrame(rows)

    if summary and not df.empty:
        # Count scaffold frequencies
        valid_df = df[df["valid"]]
        freq = Counter(valid_df["murcko_scaffold"].tolist())
        summary_rows = []
        for scaffold_smi, count in freq.most_common():
            summary_rows.append({
                "murcko_scaffold": scaffold_smi,
                "frequency": count,
                "is_singleton": count == 1,
            })
        df = pd.DataFrame(summary_rows)

    if output:
        write_output(df, output, fmt=fmt)
        tracker.set_output_file(str(output))
        logger.info(f"Scaffold results written to {output}")

    return df


# ── CLI registration ─────────────────────────────────────────────────────────

def register(app: typer.Typer) -> None:
    @app.command(name="scaffold")
    def _cli_scaffold(
        ctx: typer.Context,
        input_path: str = typer.Argument(..., help="Input file (.smi, .csv)"),
        smiles_col: str = typer.Option("smiles", "--smiles-col", help="SMILES column"),
        summary: bool = typer.Option(False, "--summary", help="Return scaffold frequency summary"),
        output: str | None = typer.Option(None, "--output", "-o", help="Output file"),
        fmt: str = typer.Option("table", "--format", "-f", help="Output format"),
    ):
        """Extract Bemis-Murcko scaffolds from molecules."""
        df = scaffold(
            input_source=input_path, smiles_col=smiles_col,
            summary=summary, output=output, fmt=fmt,
        )
        if fmt == "table" and output is None and not df.empty:
            console = Console()
            console.print(df.to_string(index=False))
