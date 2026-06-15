"""Dataset quality control."""

from __future__ import annotations

from collections import Counter

import numpy as np
import pandas as pd
import typer
from rich.console import Console

from chemget.io.readers import read_file
from chemget.io.writers import write_output
from chemget.utils.logging import get_logger
from chemget.utils.provenance import ProvenanceTracker
from chemget.utils.smiles import compute_basic_descriptors, mol_from_smiles, morgan_fingerprint

logger = get_logger()


def audit(
    input_source: str | pd.DataFrame,
    smiles_col: str = "smiles",
    output: str | None = None,
    fmt: str = "table",
) -> pd.DataFrame:
    """Run quality control on a molecule dataset.

    Parameters
    ----------
    input_source : str or pd.DataFrame
        Path to molecule file or DataFrame.
    smiles_col : str
        SMILES column name.
    output : str or None
        Output file path.
    fmt : str
        Output format.

    Returns
    -------
    pd.DataFrame
        Audit summary statistics.
    """
    from rdkit import Chem
    from rdkit.Chem import DataStructs, Scaffolds

    tracker = ProvenanceTracker("audit")
    if isinstance(input_source, str):
        tracker.set_input_file(input_source)

    # Load data
    if isinstance(input_source, pd.DataFrame):
        df = input_source
    else:
        df = read_file(input_source, smiles_col=smiles_col)

    n_rows = len(df)
    if n_rows == 0:
        logger.warning("Empty input")
        return pd.DataFrame([{"metric": "n_rows", "value": 0}])

    # Validation
    valid_mask = []
    mols = []
    invalid_count = 0
    for smi in df[smiles_col]:
        mol = mol_from_smiles(smi)
        if mol is None:
            valid_mask.append(False)
            mols.append(None)
            invalid_count += 1
        else:
            valid_mask.append(True)
            mols.append(mol)

    n_valid = sum(valid_mask)
    n_invalid = n_rows - n_valid

    # Duplicates by InChIKey
    inchikeys = []
    for mol in mols:
        if mol:
            try:
                inchikeys.append(Chem.MolToInchiKey(mol))
            except Exception:
                inchikeys.append("")
        else:
            inchikeys.append("")
    unique_ik = set(k for k in inchikeys if k)
    n_unique_inchikeys = len(unique_ik)
    n_duplicates = n_valid - n_unique_inchikeys

    # Multi-fragment / salt
    n_salt = 0
    for mol in mols:
        if mol:
            frags = Chem.GetMolFrags(mol)
            if len(frags) > 1:
                n_salt += 1

    # Missing values
    missing = {}
    for col in df.columns:
        n_miss = df[col].isna().sum()
        if n_miss > 0:
            missing[col] = int(n_miss)

    # MW distribution
    valid_mols = [m for m in mols if m is not None]
    mw_values = []
    for mol in valid_mols:
        try:
            mw_values.append(compute_basic_descriptors(mol)["molecular_weight"])
        except Exception:
            pass

    mw_mean = float(np.mean(mw_values)) if mw_values else 0.0
    mw_std = float(np.std(mw_values)) if mw_values else 0.0

    # Scaffold count
    scaffolds = set()
    for mol in valid_mols:
        try:
            murcko = Scaffolds.MurckoScaffold.GetScaffoldForMol(mol)
            if murcko:
                scaffolds.add(Chem.MolToSmiles(murcko))
        except Exception:
            pass
    n_scaffolds = len(scaffolds)

    # Scaffold singletons
    scaffold_counter = Counter()
    for mol in valid_mols:
        try:
            murcko = Scaffolds.MurckoScaffold.GetScaffoldForMol(mol)
            if murcko:
                scaffold_counter[Chem.MolToSmiles(murcko)] += 1
        except Exception:
            pass
    n_singletons = sum(1 for c in scaffold_counter.values() if c == 1)

    # Mean nearest-neighbour similarity (sample if > 1000)
    mean_nn = None
    if len(valid_mols) >= 2:
        sample = valid_mols[: min(1000, len(valid_mols))]
        fps = []
        for mol in sample:
            try:
                fp = morgan_fingerprint(mol, 2, 1024)
                fps.append(fp)
            except Exception:
                pass
        if len(fps) >= 2:
            # Sample pairwise for efficiency
            sample_fps = fps[:100]
            similarities = []
            for i in range(len(sample_fps)):
                for j in range(i + 1, len(sample_fps)):
                    try:
                        sim = DataStructs.TanimotoSimilarity(sample_fps[i], sample_fps[j])
                        similarities.append(sim)
                    except Exception:
                        pass
            if similarities:
                mean_nn = float(np.mean(similarities))

    summary = {
        "metric": [
            "n_rows", "n_valid", "n_invalid", "n_duplicates",
            "n_unique_inchikeys", "n_salt_or_multi_fragment",
            "n_scaffolds", "n_scaffold_singletons",
            "molecular_weight_mean", "molecular_weight_std",
            "mean_nn_similarity",
        ],
        "value": [
            n_rows, n_valid, n_invalid, n_duplicates,
            n_unique_inchikeys, n_salt,
            n_scaffolds, n_singletons,
            round(mw_mean, 2), round(mw_std, 2),
            round(mean_nn, 4) if mean_nn is not None else None,
        ],
    }

    # Add missing value info
    for col, count in sorted(missing.items()):
        summary["metric"].append(f"missing_{col}")
        summary["value"].append(count)

    audit_df = pd.DataFrame(summary)

    if output:
        write_output(audit_df, output, fmt=fmt)
        tracker.set_output_file(str(output))
        logger.info(f"Audit results written to {output}")

    return audit_df


# ── CLI registration ─────────────────────────────────────────────────────────

def register(app: typer.Typer) -> None:
    @app.command(name="audit")
    def _cli_audit(
        ctx: typer.Context,
        input_path: str = typer.Argument(..., help="Input file (.smi, .csv)"),
        smiles_col: str = typer.Option("smiles", "--smiles-col", help="SMILES column"),
        output: str | None = typer.Option(None, "--output", "-o", help="Output file"),
        fmt: str = typer.Option("table", "--format", "-f", help="Output format"),
    ):
        """Run quality control on a molecule dataset."""
        df = audit(input_source=input_path, smiles_col=smiles_col, output=output, fmt=fmt)
        if fmt == "table" and output is None and not df.empty:
            console = Console()
            console.print(df.to_string(index=False))
