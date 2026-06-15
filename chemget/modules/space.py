"""Chemical space projection.

Skeleton implementation — provides PCA and UMAP projection wrappers.
"""

from __future__ import annotations

import numpy as np
import pandas as pd
import typer
from rich.console import Console

from chemget.io.readers import read_file
from chemget.io.writers import write_output
from chemget.utils.logging import get_logger
from chemget.utils.provenance import ProvenanceTracker
from chemget.utils.smiles import morgan_fingerprint

logger = get_logger()


def space(
    input_source: str | pd.DataFrame,
    smiles_col: str = "smiles",
    method: str = "pca",
    features: str = "ecfp6",
    n_components: int = 2,
    random_seed: int = 42,
    output: str | None = None,
    fmt: str = "table",
) -> pd.DataFrame:
    """Project molecules into a 2D chemical space.

    Parameters
    ----------
    input_source : str or pd.DataFrame
        Input molecules.
    smiles_col : str
        SMILES column.
    method : str
        Projection method: ``pca``, ``umap``.
    features : str
        Feature type: ``ecfp6``, ``descriptors``.
    n_components : int
        Number of dimensions.
    random_seed : int
        Random seed.
    output : str or None
        Output file.
    fmt : str
        Output format.

    Returns
    -------
    pd.DataFrame
        Projected coordinates.
    """
    from rdkit import Chem

    tracker = ProvenanceTracker("space")
    if isinstance(input_source, str):
        tracker.set_input_file(input_source)
    tracker.set_random_seed(random_seed)
    tracker.set_options(method=method, features=features, n_components=n_components)

    if isinstance(input_source, pd.DataFrame):
        df = input_source
    else:
        df = read_file(input_source, smiles_col=smiles_col)

    # Compute feature matrix
    if features == "ecfp6":
        fps = []
        for smi in df[smiles_col]:
            mol = Chem.MolFromSmiles(smi)
            if mol:
                fp = morgan_fingerprint(mol, 3, 2048)
                fps.append(np.array(fp, dtype=np.float32))
            else:
                fps.append(np.zeros(2048, dtype=np.float32))
        X = np.array(fps)
    elif features == "descriptors":
        from chemget.utils.smiles import compute_basic_descriptors
        rows = []
        for smi in df[smiles_col]:
            mol = Chem.MolFromSmiles(smi)
            if mol:
                d = compute_basic_descriptors(mol)
                rows.append([d[k] for k in
                             ["molecular_weight", "logp", "tpsa", "hbd", "hba",
                              "rotatable_bonds", "ring_count", "heavy_atom_count",
                              "fraction_csp3", "qed"]])
            else:
                rows.append([0.0] * 10)
        X = np.array(rows)
    else:
        raise ValueError(f"Unknown features: {features}")

    # Project
    if method == "pca":
        from sklearn.decomposition import PCA
        proj = PCA(n_components=n_components, random_state=random_seed)
        coords = proj.fit_transform(X)
    elif method == "umap":
        try:
            import umap
        except ImportError:
            logger.warning("UMAP not installed. Falling back to PCA. Install with: pip install umap-learn")
            from sklearn.decomposition import PCA
            proj = PCA(n_components=n_components, random_state=random_seed)
            coords = proj.fit_transform(X)
        else:
            reducer = umap.UMAP(n_components=n_components, random_state=random_seed)
            coords = reducer.fit_transform(X)
    else:
        raise ValueError(f"Unknown method '{method}'. Use 'pca' or 'umap'.")

    rows = []
    for i in range(len(df)):
        rows.append({
            "molecule_id": str(df.iloc[i].get("name", "")),
            "canonical_smiles": df[smiles_col].iloc[i],
            "x": round(float(coords[i, 0]), 4),
            "y": round(float(coords[i, 1]), 4) if n_components > 1 else 0.0,
            "method": method,
            "feature_type": features,
        })

    result = pd.DataFrame(rows)

    if output:
        write_output(result, output, fmt=fmt)
        tracker.set_output_file(str(output))
        logger.info(f"Chemical space projection written to {output}")

    return result


# ── CLI registration ─────────────────────────────────────────────────────────

def register(app: typer.Typer) -> None:
    @app.command(name="space")
    def _cli_space(
        ctx: typer.Context,
        input_path: str = typer.Argument(..., help="Input file"),
        smiles_col: str = typer.Option("smiles", "--smiles-col", help="SMILES column"),
        method: str = typer.Option("pca", "--method", "-m", help="Projection method: pca, umap"),
        features: str = typer.Option("ecfp6", "--features", "-f", help="Feature type: ecfp6, descriptors"),
        output: str | None = typer.Option(None, "--output", "-o", help="Output file"),
        fmt: str = typer.Option("table", "--format", "-f", help="Output format"),
    ):
        """Project molecules into chemical space."""
        df = space(input_source=input_path, smiles_col=smiles_col, method=method,
                   features=features, output=output, fmt=fmt)
        if fmt == "table" and output is None and not df.empty:
            console = Console()
            console.print(df.to_string(index=False))
