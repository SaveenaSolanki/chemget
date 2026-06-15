"""Test train/validation/test splits."""

import pandas as pd

from chemget.modules.split import split


def test_random_split():
    df = pd.DataFrame({"smiles": [f"C{i}" for i in range(20)]})
    result = split(df, smiles_col="smiles", method="random",
                   test_size=0.2, valid_size=0.1, random_seed=42)
    assert "split" in result.columns
    counts = result["split"].value_counts()
    assert "train" in counts
    assert "test" in counts
    # Test/valid counts should be at least 1
    assert counts.get("test", 0) >= 1
    assert counts.get("valid", 0) >= 1


def test_scaffold_split():
    df = pd.DataFrame({"smiles": ["CCO", "c1ccccc1", "CCN", "c1ccncc1",
                                   "CCCO", "C1CCCCC1", "c1ccccc1C", "CCCN"]})
    result = split(df, smiles_col="smiles", method="scaffold",
                   test_size=0.25, valid_size=0.125, random_seed=42)
    assert "split" in result.columns
    assert "train" in result["split"].values
