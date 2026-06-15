"""Configuration management for chemget."""

from __future__ import annotations

from pathlib import Path
from typing import Literal

from pydantic import Field
from pydantic_settings import BaseSettings


class ChemGetConfig(BaseSettings):
    """Global chemget configuration.

    Can be set via environment variables with the prefix ``CHEMGET_``
    or by placing a ``.env`` file in the working directory.
    """

    # ── Output ──────────────────────────────────────────────────────────────
    default_output_format: Literal["table", "csv", "tsv", "json", "parquet"] = "table"
    float_precision: int = 4

    # ── Cache ────────────────────────────────────────────────────────────────
    cache_enabled: bool = True
    cache_dir: str = str(Path.home() / ".cache" / "chemget")
    cache_expire_after: int = 86400  # seconds (1 day)

    # ── Database ────────────────────────────────────────────────────────────
    pubchem_base_url: str = "https://pubchem.ncbi.nlm.nih.gov/rest/pug"
    pubchem_timeout: int = 60
    chembl_base_url: str = "https://www.ebi.ac.uk/chembl/api/data"
    chembl_timeout: int = 60
    uniprot_base_url: str = "https://rest.uniprot.org"
    uniprot_timeout: int = 60

    # ── API keys ─────────────────────────────────────────────────────────────
    pubchem_api_key: str = ""
    chembl_api_key: str = ""

    # ── Execution ───────────────────────────────────────────────────────────
    num_workers: int = Field(default=4)
    progress_bar: bool = True
    quiet: bool = False

    # ── Reproducibility ──────────────────────────────────────────────────────
    random_seed: int = 42

    # ── Provenance ────────────────────────────────────────────────────────────
    write_provenance: bool = True

    model_config = {"env_prefix": "CHEMGET_", "env_file": ".env", "extra": "ignore"}


# Global singleton instance
_config: ChemGetConfig | None = None


def get_config() -> ChemGetConfig:
    """Return the global configuration singleton."""
    global _config
    if _config is None:
        _config = ChemGetConfig()
    return _config


def reload_config() -> ChemGetConfig:
    """Force-reload configuration from environment / .env."""
    global _config
    _config = ChemGetConfig()
    return _config
