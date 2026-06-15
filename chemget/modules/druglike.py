"""Drug-likeness and developability profiling."""

from __future__ import annotations

import pandas as pd
import typer
from rich.console import Console

from chemget.io.readers import iter_smiles_from_input
from chemget.io.writers import write_output
from chemget.utils.logging import get_logger
from chemget.utils.provenance import ProvenanceTracker
from chemget.utils.smiles import compute_basic_descriptors, mol_from_smiles

logger = get_logger()


def druglike(
    input_source: str | pd.DataFrame,
    smiles_col: str = "smiles",
    output: str | None = None,
    fmt: str = "table",
) -> pd.DataFrame:
    """Compute drug-likeness and developability profiles.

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
        Drug-likeness profile with Lipinski, Veber, QED, and complexity scores.
    """
    tracker = ProvenanceTracker("druglike")
    if isinstance(input_source, str):
        tracker.set_input_file(input_source)

    rows = []
    for smiles, name in iter_smiles_from_input(input_source, smiles_col):
        mol = mol_from_smiles(smiles)
        if mol is None:
            rows.append({
                "molecule_id": name,
                "canonical_smiles": smiles,
                "valid": False,
                "lipinski_pass": False,
                "veber_pass": False,
                "qed": None,
                "molecular_complexity": None,
            })
            continue

        desc = compute_basic_descriptors(mol)

        # Lipinski
        lip_violations = 0
        if desc["molecular_weight"] > 500:
            lip_violations += 1
        if desc["logp"] > 5:
            lip_violations += 1
        if desc["hbd"] > 5:
            lip_violations += 1
        if desc["hba"] > 10:
            lip_violations += 1

        # Veber
        veber_pass = desc["rotatable_bonds"] <= 10 and desc["tpsa"] <= 140

        # Molecular complexity (chi0v approximation)
        from rdkit.Chem import Descriptors
        try:
            complexity = Descriptors.Chi0v(mol)
        except Exception:
            complexity = None

        rows.append({
            "molecule_id": name,
            "canonical_smiles": smiles,
            "valid": True,
            "lipinski_pass": lip_violations <= 1,
            "lipinski_violations": lip_violations,
            "veber_pass": veber_pass,
            "qed": round(desc["qed"], 4),
            "molecular_complexity": round(complexity, 2) if complexity else None,
            "hbd": desc["hbd"],
            "hba": desc["hba"],
            "logp": round(desc["logp"], 2),
            "molecular_weight": round(desc["molecular_weight"], 2),
            "tpsa": round(desc["tpsa"], 2),
            "rotatable_bonds": desc["rotatable_bonds"],
        })

    df = pd.DataFrame(rows)

    if output:
        write_output(df, output, fmt=fmt)
        tracker.set_output_file(str(output))
        logger.info(f"Drug-likeness results written to {output}")

    return df


# ── CLI registration ─────────────────────────────────────────────────────────

def register(app: typer.Typer) -> None:
    @app.command(name="druglike")
    def _cli_druglike(
        ctx: typer.Context,
        input_path: str = typer.Argument(..., help="Input file (.smi, .csv)"),
        smiles_col: str = typer.Option("smiles", "--smiles-col", help="SMILES column"),
        output: str | None = typer.Option(None, "--output", "-o", help="Output file"),
        fmt: str = typer.Option("table", "--format", "-f", help="Output format"),
    ):
        """Compute drug-likeness and developability profiles."""
        df = druglike(input_source=input_path, smiles_col=smiles_col, output=output, fmt=fmt)
        if fmt == "table" and output is None and not df.empty:
            console = Console()
            console.print(df.to_string(index=False))
