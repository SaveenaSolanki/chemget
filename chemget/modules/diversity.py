"""Select a diverse subset of molecules.

Skeleton implementation with MaxMin and random selection.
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
from chemget.utils.smiles import mol_from_smiles, morgan_fingerprint

logger = get_logger()


def diversity(
    input_source: str | pd.DataFrame,
    smiles_col: str = "smiles",
    n_select: int = 100,
    method: str = "maxmin",
    random_seed: int = 42,
    output: str | None = None,
    fmt: str = "table",
) -> pd.DataFrame:
    """Select a diverse subset of molecules.

    Parameters
    ----------
    input_source : str or pd.DataFrame
        Input molecules.
    smiles_col : str
        SMILES column.
    n_select : int
        Number of molecules to select.
    method : str
        Selection method: ``maxmin``, ``random``.
    random_seed : int
        Random seed.
    output : str or None
        Output file.
    fmt : str
        Output format.

    Returns
    -------
    pd.DataFrame
        Selected diverse subset.
    """
    from rdkit import DataStructs

    tracker = ProvenanceTracker("diversity")
    if isinstance(input_source, str):
        tracker.set_input_file(input_source)
    tracker.set_random_seed(random_seed)
    tracker.set_options(method=method, n_select=n_select)

    if isinstance(input_source, pd.DataFrame):
        df = input_source.copy()
    else:
        df = read_file(input_source, smiles_col=smiles_col)

    df = df.reset_index(drop=True)

    if len(df) <= n_select:
        logger.info(f"Input has {len(df)} molecules, returning all (n_select={n_select})")
        if output:
            write_output(df, output, fmt=fmt)
        return df

    if method == "random":
        np.random.seed(random_seed)
        indices = np.random.choice(len(df), n_select, replace=False)
        selected = df.iloc[indices].reset_index(drop=True)
        selected["selection_method"] = "random"
        selected["diversity_score"] = np.nan

    elif method == "maxmin":
        # Compute fingerprints
        fps = []
        valid_indices = []
        for i, smi in enumerate(df[smiles_col]):
            mol = mol_from_smiles(smi)
            if mol:
                fp = morgan_fingerprint(mol, 2, 2048)
                fps.append(fp)
                valid_indices.append(i)

        if not fps:
            return pd.DataFrame()

        np.random.seed(random_seed)
        selected_indices = [np.random.randint(len(fps))]
        remaining = list(range(len(fps)))
        remaining.remove(selected_indices[0])

        while len(selected_indices) < min(n_select, len(fps)):
            max_min_dist = -1
            best_idx = -1
            for r in remaining:
                min_dist = float("inf")
                for s in selected_indices:
                    sim = DataStructs.TanimotoSimilarity(fps[r], fps[s])
                    dist = 1.0 - sim
                    min_dist = min(min_dist, dist)
                if min_dist > max_min_dist:
                    max_min_dist = min_dist
                    best_idx = r
            if best_idx >= 0:
                selected_indices.append(best_idx)
                remaining.remove(best_idx)
            else:
                break

        selected = df.iloc[[valid_indices[i] for i in selected_indices]].reset_index(drop=True)
        selected["selection_method"] = "maxmin"
        selected["diversity_score"] = max_min_dist if remaining else np.nan

    else:
        raise ValueError(f"Unknown method '{method}'. Use 'maxmin' or 'random'.")

    if output:
        write_output(selected, output, fmt=fmt)
        tracker.set_output_file(str(output))
        logger.info(f"Diverse subset ({len(selected)} molecules) written to {output}")

    return selected


# ── CLI registration ─────────────────────────────────────────────────────────

def register(app: typer.Typer) -> None:
    @app.command(name="diversity")
    def _cli_diversity(
        ctx: typer.Context,
        input_path: str = typer.Argument(..., help="Input file"),
        smiles_col: str = typer.Option("smiles", "--smiles-col", help="SMILES column"),
        n: int = typer.Option(100, "--n", "-n", help="Number to select"),
        method: str = typer.Option("maxmin", "--method", "-m", help="Selection method: maxmin, random"),
        random_seed: int = typer.Option(42, "--seed", help="Random seed"),
        output: str | None = typer.Option(None, "--output", "-o", help="Output file"),
        fmt: str = typer.Option("table", "--format", "-f", help="Output format"),
    ):
        """Select a diverse subset of molecules."""
        df = diversity(input_source=input_path, smiles_col=smiles_col,
                       n_select=n, method=method,
                       random_seed=random_seed, output=output, fmt=fmt)
        if fmt == "table" and output is None and not df.empty:
            console = Console()
            console.print(f"[bold]{len(df)} molecules selected[/bold] via {method}")
            console.print(df.head(20).to_string(index=False))
