"""Pluggable model registry for chemget.

Supports embedding models, ADMET models, and similar prediction backends.
New models can be registered at runtime or via entry points.
"""

from __future__ import annotations

import abc
import builtins

import pandas as pd


class ModelAdapter(abc.ABC):
    """Abstract base class for all model adapters."""

    name: str = ""
    version: str = "0.0.0"
    description: str = ""
    requires_installation: list[str] = []

    @abc.abstractmethod
    def predict(self, df: pd.DataFrame, **kwargs) -> pd.DataFrame:
        """Run prediction on a DataFrame of molecules.

        The input DataFrame must contain at least a ``canonical_smiles`` column.
        Returns a DataFrame with prediction columns appended.
        """
        ...

    def check_installed(self) -> bool:
        """Check whether required dependencies are installed."""
        for pkg in self.requires_installation:
            try:
                __import__(pkg.replace("-", "_"))
            except ImportError:
                return False
        return True

    def health_check(self) -> str:
        """Return a status string: 'ok', 'not_installed', or an error."""
        if not self.check_installed():
            return "not_installed"
        return "ok"


# Global registry
_registry: dict[str, ModelAdapter] = {}


def register_adapter(adapter: ModelAdapter) -> None:
    """Register a model adapter under its ``name``."""
    _registry[adapter.name] = adapter


def get_adapter(name: str) -> ModelAdapter | None:
    """Look up a model adapter by name."""
    return _registry.get(name)


def list_models() -> list[dict[str, str]]:
    """Return a list of registered models and their status."""
    results = []
    for name, adapter in _registry.items():
        results.append({
            "name": name,
            "version": adapter.version,
            "description": adapter.description,
            "status": adapter.health_check(),
        })
    return results


class ModelRegistry:
    """Convenience wrapper around the global registry."""

    @staticmethod
    def register(adapter: ModelAdapter) -> None:
        register_adapter(adapter)

    @staticmethod
    def get(name: str) -> ModelAdapter | None:
        return get_adapter(name)

    @staticmethod
    def list() -> builtins.list[dict[str, str]]:
        return list_models()
