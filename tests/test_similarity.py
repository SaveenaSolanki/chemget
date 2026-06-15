"""Test similarity search."""

import pandas as pd

from chemget.modules.similarity import similar


def test_similar():
    query = "CCO"
    against = pd.DataFrame({"smiles": ["CCO", "c1ccccc1", "CCN"]})
    result = similar(query, against=against, top_k=3)
    assert not result.empty
    assert len(result) <= 3
    assert "similarity_score" in result.columns
    assert "candidate_smiles" in result.columns
    # CCO should be most similar to CCO
    assert result.iloc[0]["similarity_score"] >= 0.99


def test_similar_top_k():
    query = "CCO"
    against = pd.DataFrame({"smiles": ["CCO", "c1ccccc1", "CCN", "CCCO", "C1CCCCC1"]})
    result = similar(query, against=against, top_k=2)
    assert len(result) == 2
