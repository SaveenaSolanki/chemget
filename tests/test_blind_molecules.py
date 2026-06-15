"""Blind molecule tests — validate known molecules produce expected outputs."""

import pandas as pd

from chemget.modules.audit import audit
from chemget.modules.canonical import canonical
from chemget.modules.descriptors import descriptors
from chemget.modules.druglike import druglike
from chemget.modules.validate import validate
from chemget.utils.smiles import resolve_identifier

BLIND_SMILES = [
    ("CC(=O)Oc1ccccc1C(=O)O", "aspirin"),
    ("CC(C)Cc1ccc(C(C)C(=O)O)cc1", "ibuprofen"),
    ("Cn1c(=O)c2c(ncn2C)n(C)c1=O", "caffeine"),
    ("C1CCCCC1", "cyclohexane"),
    ("CCO", "ethanol"),
    ("[Na+].[Cl-]", "salt"),
    ("INVALID_SMILES_ZZZ", "bad_molecule"),
]

BLIND_DF = pd.DataFrame(
    [{"smiles": smi, "name": name} for smi, name in BLIND_SMILES]
)


class TestBlindMolecules:
    """Run blind molecules through core pipelines."""

    def test_blind_validate(self):
        df = validate(BLIND_DF)
        assert len(df) == 7
        # First 6 should be valid, last should be invalid
        assert df.iloc[:6]["is_valid"].all()
        assert not df.iloc[6]["is_valid"]

    def test_blind_canonical(self):
        df = canonical(BLIND_DF)
        assert len(df) == 7
        assert df.iloc[0]["canonical_smiles"] != ""
        assert df.iloc[6]["canonical_smiles"] == ""

    def test_blind_descriptors(self):
        df = descriptors(BLIND_DF)
        assert len(df) == 7
        # Valid molecules should have MW > 0
        assert df.iloc[0]["molecular_weight"] > 100
        assert df.iloc[6]["molecular_weight"] is None or pd.isna(df.iloc[6]["molecular_weight"])

    def test_blind_druglike(self):
        df = druglike(BLIND_DF)
        assert len(df) == 7
        assert "lipinski_pass" in df.columns

    def test_blind_audit(self):
        df = audit(BLIND_DF)
        assert not df.empty
        stats = dict(zip(df["metric"], df["value"]))
        assert stats["n_rows"] == 7
        assert stats["n_valid"] == 6
        assert stats["n_invalid"] == 1

    def test_aspirin_inchikey(self):
        """Aspirin should have known InChIKey."""
        canon, ik, source = resolve_identifier("CC(=O)Oc1ccccc1C(=O)O")
        assert canon is not None
        assert "BSYNR" in ik  # Aspirin InChIKey prefix

    def test_caffeine_inchikey(self):
        """Caffeine should have known InChIKey."""
        canon, ik, source = resolve_identifier("Cn1c(=O)c2c(ncn2C)n(C)c1=O")
        assert canon is not None
        assert ik != ""

    def test_ibuprofen_descriptors(self):
        """Ibuprofen should have reasonable descriptor values."""
        df = descriptors(pd.DataFrame({"smiles": ["CC(C)Cc1ccc(C(C)C(=O)O)cc1"]}))
        assert not df.empty
        assert 150 < df.iloc[0]["molecular_weight"] < 300
        assert 2 < df.iloc[0]["logp"] < 5
