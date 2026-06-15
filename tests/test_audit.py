"""Test dataset audit."""

import pandas as pd

from chemget.modules.audit import audit


def test_audit():
    result = audit(pd.DataFrame({"smiles": ["CCO", "c1ccccc1", "CCN"]}))
    assert not result.empty
    stats = dict(zip(result["metric"], result["value"]))
    assert stats["n_rows"] == 3
    assert stats["n_valid"] == 3


def test_audit_with_invalid():
    result = audit(pd.DataFrame({"smiles": ["CCO", "bad_smiles"]}))
    stats = dict(zip(result["metric"], result["value"]))
    assert stats["n_invalid"] == 1
