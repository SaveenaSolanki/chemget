"""Test fingerprint generation."""

import pandas as pd

from chemget.modules.fingerprints import _get_fp_config, fingerprint


def test_fingerprint_ecfp4():
    result = fingerprint(pd.DataFrame({"smiles": ["CCO", "c1ccccc1"]}),
                         fp_type="ecfp4", n_bits=1024)
    assert not result.empty
    assert "bit_0" in result.columns
    # Should have n_bits columns
    bit_cols = [c for c in result.columns if c.startswith("bit_")]
    assert len(bit_cols) == 1024


def test_fingerprint_ecfp6():
    result = fingerprint(pd.DataFrame({"smiles": ["CCO"]}),
                         fp_type="ecfp6", n_bits=2048)
    assert not result.empty
    bit_cols = [c for c in result.columns if c.startswith("bit_")]
    assert len(bit_cols) == 2048


def test_fingerprint_maccs():
    result = fingerprint(pd.DataFrame({"smiles": ["CCO"]}),
                         fp_type="maccs", n_bits=167)
    assert not result.empty


def test_fingerprint_invalid():
    result = fingerprint(pd.DataFrame({"smiles": ["bad_smiles"]}),
                         fp_type="ecfp4")
    assert not result.empty
    assert result.iloc[0]["failed"]


class TestFpConfig:
    def test_ecfp4(self):
        cfg = _get_fp_config("ecfp4", 2048)
        assert cfg["radius"] == 2

    def test_ecfp6(self):
        cfg = _get_fp_config("ecfp6", 2048)
        assert cfg["radius"] == 3

    def test_maccs(self):
        cfg = _get_fp_config("maccs", 2048)
        assert cfg["n_bits"] == 167
