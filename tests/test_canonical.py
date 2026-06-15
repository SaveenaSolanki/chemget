"""Test SMILES canonicalization."""

import pandas as pd

from chemget.modules.canonical import canonical


def test_canonical():
    result = canonical(pd.DataFrame({"smiles": ["CCO", "c1ccccc1"]}))
    assert not result.empty
    assert result["valid"].all()
    assert all(result["canonical_smiles"] != "")


def test_canonical_invalid():
    result = canonical(pd.DataFrame({"smiles": ["bad_smiles"]}))
    assert not result.iloc[0]["valid"]


def test_canonical_columns():
    result = canonical(pd.DataFrame({"smiles": ["CCO"]}))
    expected = ["input_smiles", "canonical_smiles", "inchikey", "valid"]
    for col in expected:
        assert col in result.columns, f"Missing column: {col}"
