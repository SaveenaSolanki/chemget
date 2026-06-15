"""Build ML-ready datasets from public bioactivity sources.

Skeleton implementation — builds a dataset card structure and retrieves
bioactivity data from ChEMBL.  Full workflow requires additional
development for each optional step.
"""

from __future__ import annotations

import json
from datetime import datetime, timezone
from pathlib import Path

import pandas as pd
import typer

from chemget.db.chembl import ChEMBLAdapter
from chemget.modules.split import split as _split
from chemget.modules.standardize import standardize
from chemget.utils.logging import get_logger
from chemget.utils.provenance import ProvenanceTracker

logger = get_logger()


def dataset(
    target: str = "",
    chembl_target: str = "",
    activity_type: str = "IC50",
    threshold_nm: float = 1000.0,
    output_dir: str = "chemget_dataset",
    split_method: str = "random",
    test_size: float = 0.2,
    valid_size: float = 0.1,
    random_seed: int = 42,
    max_molecules: int = 5000,
) -> dict:
    """Build an ML-ready bioactivity dataset from ChEMBL.

    Parameters
    ----------
    target : str
        Target name or gene symbol.
    chembl_target : str
        ChEMBL target ID.
    activity_type : str
        Activity type (``IC50``, ``Ki``, ``Kd``).
    threshold_nm : float
        Threshold in nM for binary classification.
    output_dir : str
        Output directory for dataset files.
    split_method : str
        Split method (``random``, ``scaffold``, ``cluster``).
    test_size : float
        Fraction of test set.
    valid_size : float
        Fraction of validation set.
    random_seed : int
        Random seed for reproducibility.
    max_molecules : int
        Maximum molecules to retrieve.

    Returns
    -------
    dict
        Paths to the generated dataset files.
    """
    tracker = ProvenanceTracker("dataset")
    tracker.set_query(f"target={target or chembl_target}, activity={activity_type}")
    tracker.set_database_source("chembl")
    tracker.set_random_seed(random_seed)
    tracker.set_options(
        threshold_nm=threshold_nm,
        split_method=split_method,
        test_size=test_size,
        valid_size=valid_size,
    )

    output_path = Path(output_dir)
    output_path.mkdir(parents=True, exist_ok=True)

    # Step 1: Fetch bioactivity data
    logger.info(f"Fetching {activity_type} data for target '{target or chembl_target}'...")
    adapter = ChEMBLAdapter()
    records = adapter.fetch_bioactivity(
        target=target,
        chembl_target_id=chembl_target,
        activity_type=activity_type,
        limit=max_molecules,
    )

    if not records:
        logger.error(f"No bioactivity data found for target '{target or chembl_target}'")
        return {"error": "No data found"}

    df = pd.DataFrame([r.model_dump() for r in records])
    logger.info(f"Retrieved {len(df)} bioactivity records")

    # Step 2: Keep only records with numeric standard_value
    df = df.dropna(subset=["standard_value"])
    df = df[df["standard_value"] >= 0]

    # Step 3: Create binary labels
    df["label"] = (df["standard_value"] <= threshold_nm).astype(int)
    n_pos = df["label"].sum()
    n_neg = len(df) - n_pos
    logger.info(f"Labels: {n_pos} active, {n_neg} inactive (threshold={threshold_nm} nM)")

    # Step 4: Standardize molecules
    std_df = standardize(
        df.rename(columns={"canonical_smiles": "smiles"}),
        smiles_col="smiles",
        remove_salts=True,
        largest_fragment=True,
    )
    df["standardized_smiles"] = std_df["standardized_smiles"].values
    df["valid"] = std_df["valid"].values
    df = df[df["valid"]].copy()

    # Step 5: Split
    split_df = _split(
        df.rename(columns={"standardized_smiles": "smiles"}),
        smiles_col="smiles",
        method=split_method,
        test_size=test_size,
        valid_size=valid_size,
        random_seed=random_seed,
    )
    df["split"] = split_df["split"].values

    # Step 6: Write output files
    molecules_file = output_path / "molecules.csv"
    labels_file = output_path / "labels.csv"
    df.to_csv(molecules_file, index=False)
    df[["split"]].to_csv(labels_file, index=False)

    # Train/val/test splits
    for split_name in ["train", "valid", "test"]:
        subset = df[df["split"] == split_name]
        if not subset.empty:
            subset.to_csv(output_path / f"{split_name}.csv", index=False)

    # Provenance
    prov_file = output_path / "provenance.json"
    with open(prov_file, "w") as f:
        json.dump(tracker.set_output_file(str(prov_file)).to_dict(), f, indent=2)

    # Dataset card
    card = {
        "dataset_name": f"{target or chembl_target}_{activity_type}",
        "description": f"ML-ready {activity_type} dataset for {target or chembl_target}",
        "target": target or chembl_target,
        "activity_type": activity_type,
        "threshold_nm": threshold_nm,
        "n_molecules": len(df),
        "n_positives": int(n_pos),
        "n_negatives": int(n_neg),
        "split_method": split_method,
        "train_size": int((df["split"] == "train").sum()),
        "valid_size": int((df["split"] == "valid").sum()),
        "test_size": int((df["split"] == "test").sum()),
        "creation_date": datetime.now(timezone.utc).isoformat(),
    }
    card_file = output_path / "dataset_card.json"
    with open(card_file, "w") as f:
        json.dump(card, f, indent=2)

    logger.info(f"Dataset written to {output_path}")
    return {
        "output_dir": str(output_path),
        "molecules_file": str(molecules_file),
        "n_molecules": len(df),
        "n_positives": int(n_pos),
        "n_negatives": int(n_neg),
    }


# ── CLI registration ─────────────────────────────────────────────────────────

def register(app: typer.Typer) -> None:
    @app.command(name="dataset")
    def _cli_dataset(
        target: str = typer.Option("", "--target", "-t", help="Target name or gene"),
        chembl_target: str = typer.Option("", "--chembl-target", help="ChEMBL target ID"),
        activity: str = typer.Option("IC50", "--activity", "-a", help="Activity type"),
        threshold_nm: float = typer.Option(1000.0, "--threshold-nm", help="Activity threshold in nM"),
        output_dir: str = typer.Option("chemget_dataset", "--output", "-o", help="Output directory"),
        split_method: str = typer.Option("random", "--split", help="Split method"),
        test_size: float = typer.Option(0.2, "--test-size", help="Test fraction"),
        valid_size: float = typer.Option(0.1, "--valid-size", help="Validation fraction"),
        random_seed: int = typer.Option(42, "--seed", help="Random seed"),
        max_molecules: int = typer.Option(5000, "--max", help="Max molecules to retrieve"),
    ):
        """Build an ML-ready bioactivity dataset from ChEMBL."""
        result = dataset(
            target=target,
            chembl_target=chembl_target,
            activity_type=activity,
            threshold_nm=threshold_nm,
            output_dir=output_dir,
            split_method=split_method,
            test_size=test_size,
            valid_size=valid_size,
            random_seed=random_seed,
            max_molecules=max_molecules,
        )
        from rich.console import Console
        console = Console()
        console.print(result)
