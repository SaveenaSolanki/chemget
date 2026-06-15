"""Test molecule standardization."""

import pandas as pd

from chemget.modules.standardize import standardize


def test_standardize_basic():
    result = standardize(pd.DataFrame({"smiles": ["CCO", "c1ccccc1"]}))
    assert not result.empty
    assert result["valid"].all()
    assert all(result["standardized_smiles"] != "")


def test_standardize_invalid():
    result = standardize(pd.DataFrame({"smiles": ["bad_smiles"]}))
    assert not result.iloc[0]["valid"]


def test_standardize_columns():
    result = standardize(pd.DataFrame({"smiles": ["CCO"]}))
    expected = ["input_smiles", "standardized_smiles", "canonical_smiles",
                "inchikey", "standardization_steps", "valid", "error_reason"]
    for col in expected:
        assert col in result.columns, f"Missing column: {col}"
