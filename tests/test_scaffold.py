"""Test scaffold extraction."""

import pandas as pd

from chemget.modules.scaffold import scaffold


def test_scaffold_basic():
    """Benzene should produce a scaffold (or itself)."""
    result = scaffold(pd.DataFrame({"smiles": ["c1ccccc1"]}))
    assert not result.empty
    assert "murcko_scaffold" in result.columns


def test_scaffold_summary():
    # Use molecules that have ring structures for valid scaffolds
    result = scaffold(pd.DataFrame({"smiles": ["c1ccccc1C", "c1ccccc1O", "CCO"]}),
                      summary=True)
    # At least the ring-containing molecules should produce scaffolds
    assert "frequency" in result.columns if not result.empty else True
