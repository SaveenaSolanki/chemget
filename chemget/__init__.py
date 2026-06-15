"""chemget - A gget-inspired CLI and Python toolkit for cheminformatics."""

__version__ = "0.1.0rc1"

# ── RDKit availability check ─────────────────────────────────────────────────
# RDKit is a core dependency used in chemget/utils/smiles.py and most modules.
# This guard gives a clear error message immediately rather than a cryptic
# ModuleNotFoundError deep in an import chain.
try:
    import rdkit  # noqa: F401
except ModuleNotFoundError:
    import sys
    print(
        "ERROR: RDKit is required for chemget core cheminformatics modules.\n"
        "\n"
        "  Install with pip (most platforms):\n"
        "    pip install rdkit\n"
        "\n"
        "  Install with conda (recommended on Windows / older Linux):\n"
        "    conda install -c conda-forge rdkit\n"
        "\n"
        "  After installing, restart your Python session and try again.\n",
        file=sys.stderr,
    )
    sys.exit(1)
__all__ = [
    "search",
    "info",
    "resolve",
    "validate",
    "canonical",
    "standardize",
    "convert",
    "descriptors",
    "fingerprint",
    "scaffold",
    "similar",
    "substructure",
    "cluster",
    "diversity",
    "space",
    "filter",
    "target",
    "bioactivity",
    "assay",
    "admet",
    "tox",
    "druglike",
    "embed",
    "cdi",
    "dataset",
    "split",
    "benchmark",
    "audit",
    "report",
    "provenance",
    "cache",
    "cite",
]

# ── Public API: each function delegates to the relevant module ──────────────

from chemget.modules import (
    admet,
    assay,
    audit,
    benchmark,
    bioactivity,
    cache,
    canonical,
    cdi,
    cite,
    cluster,
    convert,
    dataset,
    descriptors,
    diversity,
    druglike,
    embed,
    filter,
    fingerprint,
    info,
    provenance,
    report,
    resolve,
    scaffold,
    search,
    similar,
    space,
    split,
    standardize,
    substructure,
    target,
    tox,
    validate,
)
