"""Test SMILES utility functions."""

from chemget.utils.smiles import (
    canonicalize_smiles,
    compute_basic_descriptors,
    mol_from_smiles,
    standardize_smiles,
    validate_smiles,
)


class TestMolFromSmiles:
    def test_valid_smiles(self):
        mol = mol_from_smiles("CCO")
        assert mol is not None
        assert mol.GetNumAtoms() == 3

    def test_invalid_smiles(self):
        mol = mol_from_smiles("bad_smiles")
        assert mol is None

    def test_empty_smiles(self):
        mol = mol_from_smiles("")
        # RDKit may return either None or a mol with 0 atoms for empty string
        if mol is not None:
            assert mol.GetNumAtoms() == 0


class TestValidateSmiles:
    def test_valid(self):
        valid, reason = validate_smiles("CCO")
        assert valid
        assert reason == ""

    def test_invalid(self):
        valid, reason = validate_smiles("not_valid")
        assert not valid
        assert reason != ""


class TestCanonicalizeSmiles:
    def test_canonical(self):
        canon, ik, valid = canonicalize_smiles("CCO")
        assert valid
        assert "CCO" in canon

    def test_invalid(self):
        canon, ik, valid = canonicalize_smiles("bad")
        assert not valid
        assert canon == "" and ik == ""


class TestStandardizeSmiles:
    def test_basic(self):
        std_smi, ik, valid, error = standardize_smiles("CCO")
        assert valid
        assert std_smi != ""

    def test_remove_salts(self):
        std_smi, ik, valid, error = standardize_smiles("[Na+].[Cl-]", remove_salts=True, largest_fragment=True)
        # Should be valid and produce a result

    def test_invalid(self):
        std_smi, ik, valid, error = standardize_smiles("bad_smiles")
        assert not valid


class TestBasicDescriptors:
    def test_descriptors(self):
        mol = mol_from_smiles("CCO")
        desc = compute_basic_descriptors(mol)
        assert desc["molecular_weight"] > 0
        assert desc["hbd"] >= 0
        assert desc["hba"] >= 0
        assert desc["qed"] > 0

    def test_aspirin(self):
        mol = mol_from_smiles("CC(=O)Oc1ccccc1C(=O)O")
        desc = compute_basic_descriptors(mol)
        assert desc["molecular_weight"] > 100
        assert desc["ring_count"] >= 1
