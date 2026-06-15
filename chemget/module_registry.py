"""Central registry of module classifications (stable / experimental / adapter / skeleton).

This is the single source of truth for which modules are considered production-ready.
"""

from __future__ import annotations

from typing import Literal

ModuleTier = Literal["stable", "experimental", "adapter", "skeleton"]

MODULE_REGISTRY: dict[str, ModuleTier] = {
    # ── Category 1: Identity, Search & Metadata ──────────────────────────────
    "search": "stable",
    "info": "stable",
    "resolve": "stable",
    # ── Category 2: Cleaning, Validation & Conversion ────────────────────────
    "validate": "stable",
    "canonical": "stable",
    "standardize": "stable",
    "convert": "stable",
    # ── Category 3: Descriptors, Fingerprints & Scaffolds ────────────────────
    "descriptors": "stable",
    "fingerprint": "stable",
    "scaffold": "stable",
    # ── Category 4: Similarity, Substructure & Diversity ─────────────────────
    "similar": "stable",
    "substructure": "stable",
    "filter": "stable",
    "cluster": "experimental",
    "diversity": "experimental",
    "space": "experimental",
    # ── Category 5: Bioactivity & Targets ────────────────────────────────────
    "target": "stable",
    "bioactivity": "stable",
    "assay": "stable",
    # ── Category 6: ADMET, Toxicity & Safety ────────────────────────────────
    "admet": "experimental",
    "tox": "experimental",
    "druglike": "stable",
    # ── Category 7: Embeddings ───────────────────────────────────────────────
    "embed": "experimental",
    "cdi": "adapter",
    # ── Category 8: Dataset & Benchmarking ───────────────────────────────────
    "dataset": "experimental",
    "split": "experimental",
    "benchmark": "experimental",
    # ── Category 9: Reports, Audit & Reproducibility ─────────────────────────
    "audit": "stable",
    "report": "experimental",
    "provenance": "stable",
    "cache": "stable",
    "cite": "stable",
}


def get_tier(module_name: str) -> ModuleTier:
    """Return the stability tier for a module."""
    return MODULE_REGISTRY.get(module_name, "experimental")


def stable_modules() -> list[str]:
    """Return names of all stable modules."""
    return [m for m, t in MODULE_REGISTRY.items() if t == "stable"]


def experimental_modules() -> list[str]:
    """Return names of all experimental modules."""
    return [m for m, t in MODULE_REGISTRY.items() if t == "experimental"]


def list_modules_by_tier() -> dict[ModuleTier, list[str]]:
    """Return all modules grouped by tier."""
    result: dict[ModuleTier, list[str]] = {"stable": [], "experimental": [], "adapter": [], "skeleton": []}
    for m, t in MODULE_REGISTRY.items():
        result[t].append(m)
    return result
