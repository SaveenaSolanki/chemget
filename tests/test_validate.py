"""Test molecule validation."""

import pandas as pd

from chemget.modules.validate import validate


def test_validate_valid():
    result = validate(pd.DataFrame({"smiles": ["CCO", "c1ccccc1"]}))
    assert not result.empty
    assert result["is_valid"].all()


def test_validate_invalid():
    result = validate(pd.DataFrame({"smiles": ["CCO", "bad_smiles"]}))
    assert result.iloc[0]["is_valid"]
    assert not result.iloc[1]["is_valid"]


def test_validate_columns():
    result = validate(pd.DataFrame({"smiles": ["CCO"]}))
    expected = ["input_smiles", "is_valid", "error_reason",
                "parsed_atom_count", "parsed_bond_count", "sanitized"]
    for col in expected:
        assert col in result.columns, f"Missing column: {col}"
