"""Test descriptor computation."""

import pandas as pd

from chemget.modules.descriptors import descriptors


def test_descriptors_basic():
    result = descriptors(pd.DataFrame({"smiles": ["CCO", "c1ccccc1"]}))
    assert not result.empty
    assert "canonical_smiles" in result.columns
    assert "molecular_weight" in result.columns
    assert len(result) == 2


def test_descriptors_invalid():
    result = descriptors(pd.DataFrame({"smiles": ["CCO", "bad_smiles"]}))
    assert len(result) == 2
    # Invalid SMILES should have None descriptors
    import numpy as np
    assert result.iloc[1]["molecular_weight"] is None or np.isnan(result.iloc[1]["molecular_weight"])


def test_descriptors_columns():
    result = descriptors(pd.DataFrame({"smiles": ["CCO"]}))
    expected = [
        "molecule_id", "canonical_smiles",
        "molecular_weight", "exact_mass", "logp", "tpsa",
        "hbd", "hba", "rotatable_bonds", "ring_count",
        "aromatic_ring_count", "heavy_atom_count",
        "formal_charge", "fraction_csp3", "qed",
    ]
    for col in expected:
        assert col in result.columns, f"Missing column: {col}"
