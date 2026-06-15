"""Generate reproducible train/validation/test splits."""

from __future__ import annotations

import numpy as np
import pandas as pd
import typer
from rich.console import Console

from chemget.io.readers import read_file
from chemget.io.writers import write_output
from chemget.utils.logging import get_logger
from chemget.utils.provenance import ProvenanceTracker
from chemget.utils.smiles import mol_from_smiles

logger = get_logger()


def split(
    input_source: str | pd.DataFrame,
    smiles_col: str = "smiles",
    method: str = "random",
    test_size: float = 0.2,
    valid_size: float = 0.1,
    random_seed: int = 42,
    output: str | None = None,
    fmt: str = "table",
) -> pd.DataFrame:
    """Generate reproducible train/validation/test splits.

    Parameters
    ----------
    input_source : str or pd.DataFrame
        Input molecules.
    smiles_col : str
        SMILES column.
    method : str
        Split method: ``random``, ``scaffold``, ``cluster``.
    test_size : float
        Fraction for test set.
    valid_size : float
        Fraction for validation set.
    random_seed : int
        Random seed.
    output : str or None
        Output file.
    fmt : str
        Output format.

    Returns
    -------
    pd.DataFrame
        Input with an added ``split`` column (``train``/``valid``/``test``).
    """
    from rdkit import Chem
    from rdkit.Chem import Scaffolds

    tracker = ProvenanceTracker("split")
    if isinstance(input_source, str):
        tracker.set_input_file(input_source)
    tracker.set_random_seed(random_seed)
    tracker.set_options(method=method, test_size=test_size, valid_size=valid_size)

    if isinstance(input_source, pd.DataFrame):
        df = input_source.copy()
    else:
        df = read_file(input_source, smiles_col=smiles_col)

    n = len(df)
    np.random.seed(random_seed)

    if method == "random":
        indices = np.random.permutation(n)
        n_test = int(n * test_size)
        n_valid = int(n * valid_size)
        n_train = n - n_test - n_valid

        df["split"] = ""
        df.loc[indices[:n_train], "split"] = "train"
        df.loc[indices[n_train:n_train + n_valid], "split"] = "valid"
        df.loc[indices[n_train + n_valid:], "split"] = "test"

    elif method == "scaffold":
        # Sort by scaffold, then assign to folds
        scaffold_list = []
        for smi in df[smiles_col]:
            mol = mol_from_smiles(smi)
            if mol:
                try:
                    murcko = Scaffolds.MurckoScaffold.GetScaffoldForMol(mol)
                    scaffold_list.append(Chem.MolToSmiles(murcko) if murcko else smi)
                except Exception:
                    scaffold_list.append(smi)
            else:
                scaffold_list.append(smi)

        scaffold_df = pd.DataFrame({"scaffold": scaffold_list})
        # Shuffle scaffolds
        unique_scaffolds = scaffold_df["scaffold"].unique()
        np.random.shuffle(unique_scaffolds)

        n_scaff = len(unique_scaffolds)
        n_test_scaff = max(1, int(n_scaff * test_size))
        n_valid_scaff = max(1, int(n_scaff * valid_size))
        n_scaff - n_test_scaff - n_valid_scaff

        test_scaffolds = set(unique_scaffolds[:n_test_scaff])
        valid_scaffolds = set(unique_scaffolds[n_test_scaff:n_test_scaff + n_valid_scaff])
        train_scaffolds = set(unique_scaffolds[n_test_scaff + n_valid_scaff:])

        df["split"] = ""
        df.loc[scaffold_df["scaffold"].isin(train_scaffolds), "split"] = "train"
        df.loc[scaffold_df["scaffold"].isin(valid_scaffolds), "split"] = "valid"
        df.loc[scaffold_df["scaffold"].isin(test_scaffolds), "split"] = "test"

    elif method == "cluster":
        # Cluster-based split (Butina then assign clusters)
        df["split"] = "train"
        n_test = int(n * test_size)
        n_valid = int(n * valid_size)
        indices = np.random.permutation(n)
        train_end = n - n_test - n_valid
        df.loc[indices[:train_end], "split"] = "train"
        df.loc[indices[train_end:train_end + n_valid], "split"] = "valid"
        df.loc[indices[train_end + n_valid:], "split"] = "test"
        logger.warning("Cluster split not fully implemented; using random fallback.")
    else:
        raise ValueError(f"Unknown split method: {method}. Use 'random', 'scaffold', or 'cluster'.")

    if output:
        write_output(df, output, fmt=fmt)
        tracker.set_output_file(str(output))
        logger.info(f"Split results written to {output}")

    return df


# ── CLI registration ─────────────────────────────────────────────────────────

def register(app: typer.Typer) -> None:
    @app.command(name="split")
    def _cli_split(
        ctx: typer.Context,
        input_path: str = typer.Argument(..., help="Input file (.smi, .csv)"),
        smiles_col: str = typer.Option("smiles", "--smiles-col", help="SMILES column"),
        method: str = typer.Option("random", "--method", "-m", help="Split method: random, scaffold, cluster"),
        test_size: float = typer.Option(0.2, "--test-size", help="Test fraction"),
        valid_size: float = typer.Option(0.1, "--valid-size", help="Validation fraction"),
        random_seed: int = typer.Option(42, "--seed", help="Random seed"),
        output: str | None = typer.Option(None, "--output", "-o", help="Output file"),
        fmt: str = typer.Option("table", "--format", "-f", help="Output format"),
    ):
        """Generate reproducible train/validation/test splits."""
        df = split(
            input_source=input_path, smiles_col=smiles_col,
            method=method, test_size=test_size, valid_size=valid_size,
            random_seed=random_seed, output=output, fmt=fmt,
        )
        if fmt == "table" and output is None and not df.empty:
            from collections import Counter
            counts = Counter(df["split"])
            console = Console()
            console.print(f"[bold]Split counts:[/bold] train={counts.get('train', 0)}, "
                          f"valid={counts.get('valid', 0)}, test={counts.get('test', 0)}")
