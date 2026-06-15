"""Compute molecular descriptors."""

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


# Standard descriptor column definitions
BASIC_DESC_COLS = [
    "molecular_weight", "exact_mass", "logp", "tpsa", "hbd", "hba",
    "rotatable_bonds", "ring_count", "aromatic_ring_count",
    "heavy_atom_count", "formal_charge", "fraction_csp3", "qed",
]


def descriptors(
    input_source: str | pd.DataFrame,
    smiles_col: str = "smiles",
    kind: str = "rdkit",
    output: str | None = None,
    fmt: str = "table",
) -> pd.DataFrame:
    """Compute molecular descriptors.

    Parameters
    ----------
    input_source : str or pd.DataFrame
        Path to molecule file or DataFrame.
    smiles_col : str
        SMILES column name.
    kind : str
        Descriptor set: ``'rdkit'`` (basic), ``'rdkit_full'``, or ``'mordred'``.
    output : str or None
        Output file path.
    fmt : str
        Output format.

    Returns
    -------
    pd.DataFrame
        Descriptor values with a ``molecule_id`` and ``canonical_smiles`` column.
    """
    tracker = ProvenanceTracker("descriptors")
    if isinstance(input_source, str):
        tracker.set_input_file(input_source)
    tracker.set_options(kind=kind)

    if kind == "mordred":
        return _compute_mordred(input_source, smiles_col, output, fmt, tracker)

    rows = []
    for smiles, name in iter_smiles_from_input(input_source, smiles_col):
        mol = mol_from_smiles(smiles)
        if mol is None:
            row = {"molecule_id": name, "canonical_smiles": smiles}
            for col in BASIC_DESC_COLS:
                row[col] = None
            rows.append(row)
            continue
        desc = compute_basic_descriptors(mol)
        row = {"molecule_id": name, "canonical_smiles": smiles}
        row.update(desc)
        rows.append(row)

    df = pd.DataFrame(rows)

    if output:
        write_output(df, output, fmt=fmt)
        tracker.set_output_file(str(output))
        logger.info(f"Descriptors written to {output}")

    return df


def _compute_mordred(
    input_source: str | pd.DataFrame,
    smiles_col: str,
    output: str | None,
    fmt: str,
    tracker: ProvenanceTracker,
) -> pd.DataFrame:
    """Compute Mordred descriptors (requires mordredcommunity)."""
    try:
        from mordred import Calculator
        from mordred import descriptors as mordred_descs
    except ImportError:
        logger.warning(
            "Mordred not installed. Falling back to basic RDKit descriptors. "
            "Install with: pip install mordredcommunity"
        )
        return descriptors(input_source, smiles_col=smiles_col, kind="rdkit",
                           output=output, fmt=fmt)

    calc = Calculator(mordred_descs, ignore_3D=True)
    mol_smiles_pairs = list(iter_smiles_from_input(input_source, smiles_col))
    mols = []
    valid_indices = []
    for i, (smiles, name) in enumerate(mol_smiles_pairs):
        mol = mol_from_smiles(smiles)
        mols.append(mol)
        if mol is not None:
            valid_indices.append(i)

    if valid_indices:
        valid_mols = [mols[i] for i in valid_indices]
        mordred_df = calc.pandas(valid_mols)
        # Reindex to full set
        rows = []
        for i, (smiles, name) in enumerate(mol_smiles_pairs):
            if i in valid_indices:
                idx = valid_indices.index(i)
                row = {"molecule_id": name, "canonical_smiles": smiles}
                for col in mordred_df.columns:
                    row[str(col)] = mordred_df.iloc[idx].get(col, None)
                rows.append(row)
            else:
                row = {"molecule_id": name, "canonical_smiles": smiles}
                rows.append(row)
        df = pd.DataFrame(rows)
    else:
        df = pd.DataFrame()

    if output:
        write_output(df, output, fmt=fmt)
        tracker.set_output_file(str(output))
        logger.info(f"Mordred descriptors written to {output}")

    return df


# ── CLI registration ─────────────────────────────────────────────────────────

def register(app: typer.Typer) -> None:
    @app.command(name="descriptors")
    def _cli_descriptors(
        ctx: typer.Context,
        input_path: str = typer.Argument(..., help="Input file (.smi, .csv)"),
        smiles_col: str = typer.Option("smiles", "--smiles-col", help="SMILES column"),
        kind: str = typer.Option("rdkit", "--type", "-t", help="Descriptor type: rdkit, rdkit_full, mordred"),
        output: str | None = typer.Option(None, "--output", "-o", help="Output file"),
        fmt: str = typer.Option("table", "--format", "-f", help="Output format"),
    ):
        """Compute molecular descriptors."""
        df = descriptors(
            input_source=input_path, smiles_col=smiles_col,
            kind=kind, output=output, fmt=fmt,
        )
        if fmt == "table" and output is None and not df.empty:
            console = Console()
            console.print(df.to_string(index=False))
