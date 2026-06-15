"""Benchmark molecular representations with baseline models.

Skeleton implementation — provides the CLI structure and basic
scikit-learn model benchmarking.
"""

from __future__ import annotations

import numpy as np
import pandas as pd
import typer
from rich.console import Console

from chemget.io.readers import read_file
from chemget.utils.logging import get_logger
from chemget.utils.provenance import ProvenanceTracker
from chemget.utils.smiles import morgan_fingerprint

logger = get_logger()


def benchmark(
    dataset_path: str,
    label_col: str = "label",
    smiles_col: str = "smiles",
    feature_types: list[str] = None,
    model_names: list[str] = None,
    split_col: str = "split",
    random_seed: int = 42,
    output: str | None = None,
) -> pd.DataFrame:
    """Benchmark molecular representations on a dataset.

    Parameters
    ----------
    dataset_path : str
        Path to dataset CSV.
    label_col : str
        Column with labels.
    smiles_col : str
        SMILES column.
    feature_types : list of str
        Feature types to benchmark (``ecfp6``, ``rdkit``, etc.).
    model_names : list of str
        Scikit-learn model names (``rf``, ``svm``, ``xgb``).
    split_col : str
        Column with split assignments.
    random_seed : int
        Random seed.
    output : str or None
        Output file for results.

    Returns
    -------
    pd.DataFrame
        Benchmark results.
    """
    tracker = ProvenanceTracker("benchmark")
    tracker.set_input_file(dataset_path)
    tracker.set_random_seed(random_seed)
    tracker.set_options(feature_types=feature_types, model_names=model_names)

    feature_types = feature_types or ["ecfp6"]
    model_names = model_names or ["rf"]

    df = read_file(dataset_path, smiles_col=smiles_col)

    if label_col not in df.columns:
        raise ValueError(f"Label column '{label_col}' not found in dataset")
    if split_col not in df.columns:
        logger.warning(f"Split column '{split_col}' not found; using random 80/20 split")
        from sklearn.model_selection import train_test_split
        train_idx, test_idx = train_test_split(
            np.arange(len(df)), test_size=0.2, random_state=random_seed
        )
        df[split_col] = "test"
        df.loc[train_idx, split_col] = "train"

    train_df = df[df[split_col] == "train"]
    test_df = df[df[split_col] == "test"]

    if train_df.empty or test_df.empty:
        raise ValueError("Train or test split is empty")

    results = []

    # For each feature type, compute features and evaluate
    for feat_type in feature_types:
        logger.info(f"Computing features: {feat_type}")
        X_train, X_test = _compute_features(train_df, test_df, feat_type, smiles_col)
        y_train = train_df[label_col].values
        y_test = test_df[label_col].values

        skip_nan = np.isnan(y_train) | np.isnan(y_test)
        if skip_nan.any():
            logger.warning(f"Dropping {skip_nan.sum()} rows with NaN labels")

        for model_name in model_names:
            logger.info(f"Training model: {model_name} on {feat_type}")
            try:
                score = _evaluate_model(model_name, X_train, y_train, X_test, y_test, random_seed)
                results.append({
                    "feature_type": feat_type,
                    "model": model_name,
                    **score,
                })
            except Exception as e:
                logger.error(f"Benchmark failed for {feat_type} + {model_name}: {e}")

    results_df = pd.DataFrame(results)

    if output:
        results_df.to_csv(output, index=False)
        tracker.set_output_file(output)
        logger.info(f"Benchmark results written to {output}")

    return results_df


def _compute_features(
    train_df: pd.DataFrame,
    test_df: pd.DataFrame,
    feat_type: str,
    smiles_col: str,
) -> tuple:
    """Compute feature matrices for train and test sets."""
    from rdkit import Chem

    all_df = pd.concat([train_df, test_df], ignore_index=True)
    fps = []
    for smi in all_df[smiles_col]:
        mol = Chem.MolFromSmiles(smi)
        if mol is None:
            fps.append(np.zeros(2048, dtype=np.float32))
        else:
            if feat_type == "ecfp6":
                fp = morgan_fingerprint(mol, 3, 2048)
            elif feat_type == "ecfp4":
                fp = morgan_fingerprint(mol, 2, 2048)
            elif feat_type == "maccs":
                from rdkit.Chem import rdMolDescriptors
                fp = rdMolDescriptors.GetMACCSKeysFingerprint(mol)
            else:
                fp = morgan_fingerprint(mol, 2, 2048)
            fps.append(np.array(fp, dtype=np.float32))

    X = np.array(fps)
    n_train = len(train_df)
    return X[:n_train], X[n_train:]


def _evaluate_model(
    model_name: str,
    X_train: np.ndarray,
    y_train: np.ndarray,
    X_test: np.ndarray,
    y_test: np.ndarray,
    random_seed: int,
) -> dict[str, float]:
    """Evaluate a single model and return metrics."""
    from sklearn.ensemble import GradientBoostingClassifier, RandomForestClassifier
    from sklearn.linear_model import LogisticRegression
    from sklearn.metrics import (
        average_precision_score,
        balanced_accuracy_score,
        f1_score,
        precision_score,
        recall_score,
        roc_auc_score,
    )
    from sklearn.svm import SVC

    model_map = {
        "rf": RandomForestClassifier(n_estimators=100, random_state=random_seed, n_jobs=-1),
        "svm": SVC(kernel="rbf", probability=True, random_state=random_seed),
        "lr": LogisticRegression(max_iter=1000, random_state=random_seed),
        "xgb": GradientBoostingClassifier(n_estimators=100, random_state=random_seed),
    }

    model = model_map.get(model_name)
    if model is None:
        raise ValueError(f"Unknown model '{model_name}'. Available: {list(model_map.keys())}")

    # Remove NaN labels
    train_mask = ~np.isnan(y_train.astype(float))
    test_mask = ~np.isnan(y_test.astype(float))

    if train_mask.sum() == 0 or test_mask.sum() == 0:
        return {"error": "No valid labels"}

    # Handle binary classification
    unique = np.unique(y_train[train_mask].astype(int))
    if len(unique) < 2:
        return {"error": "Only one class in training data"}

    model.fit(X_train[train_mask], y_train[train_mask].astype(int))
    y_pred = model.predict(X_test[test_mask])
    y_prob = model.predict_proba(X_test[test_mask])[:, 1]

    y_test_bin = y_test[test_mask].astype(int)

    return {
        "roc_auc": round(roc_auc_score(y_test_bin, y_prob), 4),
        "pr_auc": round(average_precision_score(y_test_bin, y_prob), 4),
        "balanced_accuracy": round(balanced_accuracy_score(y_test_bin, y_pred), 4),
        "f1": round(f1_score(y_test_bin, y_pred), 4),
        "precision": round(precision_score(y_test_bin, y_pred, zero_division=0), 4),
        "recall": round(recall_score(y_test_bin, y_pred, zero_division=0), 4),
        "n_train": int(train_mask.sum()),
        "n_test": int(test_mask.sum()),
    }


# ── CLI registration ─────────────────────────────────────────────────────────

def register(app: typer.Typer) -> None:
    @app.command(name="benchmark")
    def _cli_benchmark(
        dataset: str = typer.Argument(..., help="Dataset CSV path"),
        label_col: str = typer.Option("label", "--label-col", help="Label column"),
        smiles_col: str = typer.Option("smiles", "--smiles-col", help="SMILES column"),
        feature_types: list[str] = typer.Option(["ecfp6"], "--features", "-f", help="Feature types"),
        model_names: list[str] = typer.Option(["rf"], "--models", "-m", help="Model names"),
        split_col: str = typer.Option("split", "--split-col", help="Split column"),
        random_seed: int = typer.Option(42, "--seed", help="Random seed"),
        output: str | None = typer.Option(None, "--output", "-o", help="Output file"),
    ):
        """Benchmark molecular representations with baseline models."""
        df = benchmark(
            dataset_path=dataset, label_col=label_col,
            smiles_col=smiles_col, feature_types=feature_types,
            model_names=model_names, split_col=split_col,
            random_seed=random_seed, output=output,
        )
        if not df.empty:
            console = Console()
            console.print(df.to_string(index=False))
