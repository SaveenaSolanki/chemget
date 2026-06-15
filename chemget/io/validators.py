"""Input/output path and format validators."""

from __future__ import annotations

from pathlib import Path

SUPPORTED_INPUT_EXTENSIONS = {".smi", ".csv", ".tsv", ".txt", ".sdf", ".mol", ".parquet", ".json"}
SUPPORTED_OUTPUT_EXTENSIONS = {".csv", ".tsv", ".json", ".parquet", ".sdf", ".smi", ".npy", ".npz"}


def validate_input_path(path: str | Path) -> Path:
    """Validate that an input file exists and has a supported extension."""
    p = Path(path)
    if not p.exists():
        raise FileNotFoundError(f"Input file not found: {p}")
    if p.suffix.lower() not in SUPPORTED_INPUT_EXTENSIONS:
        raise ValueError(
            f"Unsupported input extension '{p.suffix}'. "
            f"Supported: {', '.join(sorted(SUPPORTED_INPUT_EXTENSIONS))}"
        )
    return p


def validate_output_path(
    path: str | Path,
    overwrite: bool = False,
) -> Path:
    """Validate an output path, optionally checking for overwrite."""
    p = Path(path)
    if p.exists() and not overwrite:
        raise FileExistsError(
            f"Output file exists: {p}. Use --overwrite or set overwrite=True."
        )
    # Create parent directories if needed
    p.parent.mkdir(parents=True, exist_ok=True)
    return p


def guess_format(path: str | Path | None) -> str:
    """Guess the output format from a file path's extension."""
    if path is None:
        return "table"
    p = Path(path)
    ext = p.suffix.lower().lstrip(".")
    if ext in ("csv", "tsv", "json", "parquet", "sdf", "smi", "npy", "npz"):
        return ext
    return "csv"
