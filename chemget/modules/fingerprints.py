"""Generate molecular fingerprints."""

from __future__ import annotations

import numpy as np
import pandas as pd
import typer
from rich.console import Console

from chemget.io.readers import iter_smiles_from_input
from chemget.io.writers import write_output
from chemget.utils.logging import get_logger
from chemget.utils.provenance import ProvenanceTracker
from chemget.utils.smiles import mol_from_smiles

logger = get_logger()


def fingerprint(
    input_source: str | pd.DataFrame,
    smiles_col: str = "smiles",
    fp_type: str = "ecfp4",
    n_bits: int = 2048,
    output: str | None = None,
    fmt: str = "parquet",
) -> pd.DataFrame:
    """Generate molecular fingerprints.

    Parameters
    ----------
    input_source : str or pd.DataFrame
        Path to molecule file or DataFrame.
    smiles_col : str
        SMILES column name.
    fp_type : str
        Fingerprint type: ``ecfp4``, ``ecfp6``, ``maccs``, ``rdkit``, ``atompair``, ``topological_torsion``.
    n_bits : int
        Number of bits (for Morgan fingerprints).
    output : str or None
        Output file path.
    fmt : str
        Output format (parquet, csv, npy, npz).

    Returns
    -------
    pd.DataFrame
        Fingerprint matrix with molecule metadata.
    """
    from rdkit import Chem
    from rdkit.Chem import AllChem, rdMolDescriptors

    tracker = ProvenanceTracker("fingerprint")
    if isinstance(input_source, str):
        tracker.set_input_file(input_source)
    tracker.set_options(fp_type=fp_type, n_bits=n_bits)

    # Map type to parameters
    fp_config = _get_fp_config(fp_type, n_bits)

    rows = []
    for smiles, name in iter_smiles_from_input(input_source, smiles_col):
        mol = mol_from_smiles(smiles)
        if mol is None:
            rows.append({
                "molecule_id": name, "canonical_smiles": smiles,
                "failed": True, "error_reason": "Invalid SMILES",
            })
            continue

        try:
            if fp_config["method"] == "morgan":
                fp = AllChem.GetMorganFingerprintAsBitVect(
                    mol, fp_config["radius"], nBits=fp_config["n_bits"]
                )
            elif fp_config["method"] == "maccs":
                fp = rdMolDescriptors.GetMACCSKeysFingerprint(mol)
            elif fp_config["method"] == "rdkit":
                fp = Chem.RDKFingerprint(mol, fpSize=fp_config["n_bits"])
            elif fp_config["method"] == "atompair":
                fp = rdMolDescriptors.GetHashedAtomPairFingerprintAsBitVect(
                    mol, nBits=fp_config["n_bits"]
                )
            elif fp_config["method"] == "topological_torsion":
                fp = rdMolDescriptors.GetHashedTopologicalTorsionFingerprintAsBitVect(
                    mol, nBits=fp_config["n_bits"]
                )
            else:
                rows.append({
                    "molecule_id": name, "canonical_smiles": smiles,
                    "failed": True, "error_reason": f"Unknown type: {fp_type}",
                })
                continue

            arr = np.array(fp, dtype=np.uint8)
            row = {"molecule_id": name, "canonical_smiles": smiles,
                   "failed": False, "error_reason": ""}
            for i, val in enumerate(arr):
                row[f"bit_{i}"] = int(val)
            rows.append(row)

        except Exception as e:
            rows.append({
                "molecule_id": name, "canonical_smiles": smiles,
                "failed": True, "error_reason": str(e),
            })

    df = pd.DataFrame(rows)

    if output:
        write_output(df, output, fmt=fmt)
        tracker.set_output_file(str(output))
        logger.info(f"Fingerprints written to {output}")

    return df


def _get_fp_config(fp_type: str, n_bits: int) -> dict:
    """Map fingerprint type to method configuration."""
    configs = {
        "ecfp4": {"method": "morgan", "radius": 2, "n_bits": n_bits},
        "ecfp6": {"method": "morgan", "radius": 3, "n_bits": n_bits},
        "morgan": {"method": "morgan", "radius": 2, "n_bits": n_bits},
        "maccs": {"method": "maccs", "n_bits": 167},
        "rdkit": {"method": "rdkit", "n_bits": n_bits},
        "atompair": {"method": "atompair", "n_bits": n_bits},
        "topological_torsion": {"method": "topological_torsion", "n_bits": n_bits},
        "tt": {"method": "topological_torsion", "n_bits": n_bits},
    }
    base = fp_type.lower().replace("-", "_")
    if base in configs:
        return configs[base]
    # Default to ECFP4
    logger.warning(f"Unknown fingerprint type '{fp_type}', falling back to ECFP4")
    return configs["ecfp4"]


# ── CLI registration ─────────────────────────────────────────────────────────

def register(app: typer.Typer) -> None:
    @app.command(name="fingerprint")
    def _cli_fingerprint(
        ctx: typer.Context,
        input_path: str = typer.Argument(..., help="Input file (.smi, .csv)"),
        smiles_col: str = typer.Option("smiles", "--smiles-col", help="SMILES column"),
        fp_type: str = typer.Option("ecfp4", "--type", "-t", help="Fingerprint type: ecfp4, ecfp6, maccs, rdkit, atompair"),
        n_bits: int = typer.Option(2048, "--n-bits", help="Number of bits"),
        output: str | None = typer.Option(None, "--output", "-o", help="Output file"),
        fmt: str = typer.Option("parquet", "--format", "-f", help="Output format"),
    ):
        """Generate molecular fingerprints."""
        df = fingerprint(
            input_source=input_path, smiles_col=smiles_col,
            fp_type=fp_type, n_bits=n_bits,
            output=output, fmt=fmt,
        )
        if output is None:
            console = Console()
            if not df.empty:
                n_ok = (~df.get("failed", pd.Series([True]))).sum()
                console.print(f"[bold]Fingerprints generated:[/bold] {n_ok} molecules")
                console.print(df[["molecule_id", "canonical_smiles", "failed"]].to_string(index=False))
