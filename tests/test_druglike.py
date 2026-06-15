"""Test drug-likeness profiling."""

import pandas as pd

from chemget.modules.druglike import druglike


def test_druglike_basic():
    result = druglike(pd.DataFrame({"smiles": ["CCO", "c1ccccc1"]}))
    assert not result.empty
    assert "lipinski_pass" in result.columns
    assert "qed" in result.columns
    assert "veber_pass" in result.columns


def test_druglike_invalid():
    result = druglike(pd.DataFrame({"smiles": ["bad_smiles"]}))
    assert not result.iloc[0]["valid"]
