"""Verify that the package can be imported."""

import chemget


def test_version():
    assert chemget.__version__ == "0.1.0"


def test_import_modules():
    """Verify all expected module functions exist."""
    expected = [
        "search", "info", "resolve", "validate", "canonical",
        "standardize", "convert", "descriptors", "fingerprint",
        "scaffold", "similar", "substructure", "cluster",
        "diversity", "space", "filter", "target", "bioactivity",
        "assay", "admet", "tox", "druglike", "embed", "cdi",
        "dataset", "split", "benchmark", "audit", "report",
        "provenance", "cache", "cite",
    ]
    for name in expected:
        assert hasattr(chemget, name), f"Missing module: {name}"
        assert callable(getattr(chemget, name)), f"Not callable: {name}"
