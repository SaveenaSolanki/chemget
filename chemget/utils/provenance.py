"""Provenance tracking for chemget modules."""

from __future__ import annotations

import json
import platform
import sys
from datetime import datetime, timezone
from pathlib import Path
from typing import Any

import chemget
from chemget.config import get_config
from chemget.schemas import ProvenanceRecord


class ProvenanceTracker:
    """Track provenance for a module execution.

    Records module name, query, options, dependency versions, and
    timestamps to support reproducible science.
    """

    def __init__(self, module_name: str):
        self.module_name = module_name
        self.fields: dict[str, Any] = {}

    def set_query(self, query: str) -> ProvenanceTracker:
        self.fields["query"] = query
        return self

    def set_input_file(self, path: str) -> ProvenanceTracker:
        self.fields["input_file"] = path
        return self

    def set_output_file(self, path: str) -> ProvenanceTracker:
        self.fields["output_file"] = path
        return self

    def set_output_format(self, fmt: str) -> ProvenanceTracker:
        self.fields["output_format"] = fmt
        return self

    def set_database_source(self, source: str) -> ProvenanceTracker:
        self.fields["database_source"] = source
        return self

    def set_api_endpoint(self, url: str) -> ProvenanceTracker:
        self.fields["api_endpoint"] = url
        return self

    def set_model(self, name: str, version: str = "") -> ProvenanceTracker:
        self.fields["model_name"] = name
        self.fields["model_version"] = version
        return self

    def set_random_seed(self, seed: int) -> ProvenanceTracker:
        self.fields["random_seed"] = seed
        return self

    def set_options(self, **kwargs) -> ProvenanceTracker:
        self.fields["options"] = kwargs
        return self

    def _collect_dependency_versions(self) -> dict[str, str]:
        deps: dict[str, str] = {
            "python": sys.version.split()[0],
            "chemget": chemget.__version__,
            "platform": platform.platform(),
        }
        for pkg_name, mod_name in [
            ("numpy", "numpy"),
            ("pandas", "pandas"),
            ("rdkit", "rdkit"),
            ("sklearn", "sklearn"),
            ("requests", "requests"),
        ]:
            try:
                mod = __import__(mod_name)
                deps[pkg_name] = mod.__version__
            except Exception:
                pass
        return deps

    def build(self) -> ProvenanceRecord:
        """Build the provenance record from accumulated fields."""
        cfg = get_config()
        return ProvenanceRecord(
            module_name=self.module_name,
            chemget_version=chemget.__version__,
            timestamp=datetime.now(timezone.utc).isoformat(),
            random_seed=cfg.random_seed,
            dependency_versions=self._collect_dependency_versions(),
            **self.fields,
        )

    def to_dict(self) -> dict[str, Any]:
        """Build and return provenance as a plain dictionary."""
        return self.build().model_dump()

    def to_json(self, indent: int = 2) -> str:
        """Build and return provenance as a JSON string."""
        return self.build().model_dump_json(indent=indent)


def get_provenance() -> ProvenanceTracker:
    """Return a fresh ProvenanceTracker instance.

    Use this inside each module to start tracking provenance::

        prov = get_provenance()
        prov.set_query("aspirin")
        prov.set_database_source("PubChem")
        ...
    """
    return ProvenanceTracker("")


def write_provenance_file(
    tracker: ProvenanceTracker,
    output_dir: str | Path,
    filename: str = "provenance.json",
) -> Path:
    """Write provenance to a JSON file alongside module outputs."""
    output_dir = Path(output_dir)
    output_dir.mkdir(parents=True, exist_ok=True)
    path = output_dir / filename
    with open(path, "w") as f:
        json.dump(tracker.to_dict(), f, indent=2)
    return path
