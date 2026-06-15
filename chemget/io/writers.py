"""Output writers for chemget."""

from __future__ import annotations

from pathlib import Path
from typing import Any

import pandas as pd

SUPPORTED_FORMATS = {"table", "csv", "tsv", "json", "parquet", "sdf"}


def write_csv(df: pd.DataFrame, path: str | Path, **kwargs) -> None:
    """Write a DataFrame to CSV."""
    df.to_csv(path, index=False, **kwargs)


def write_parquet(df: pd.DataFrame, path: str | Path, **kwargs) -> None:
    """Write a DataFrame to Parquet."""
    df.to_parquet(path, index=False, **kwargs)


def write_json(df: pd.DataFrame, path: str | Path, **kwargs) -> None:
    """Write a DataFrame to JSON (records orientation)."""
    df.to_json(path, orient="records", indent=2, **kwargs)


def write_sdf(
    df: pd.DataFrame,
    path: str | Path,
    smiles_col: str = "smiles",
    name_col: str = "name",
    mol_block_col: str = "",
) -> None:
    """Write molecules to an SDF file.

    Requires RDKit.  The DataFrame must contain a SMILES column; if a
    ``mol_block`` column exists (or is supplied via *mol_block_col*) it will
    be used directly.
    """
    from rdkit import Chem

    path = Path(path)
    writer = Chem.SDWriter(str(path))
    written = 0
    for _, row in df.iterrows():
        if mol_block_col and row.get(mol_block_col):
            mol = Chem.MolFromMolBlock(str(row[mol_block_col]))
        else:
            mol = Chem.MolFromSmiles(str(row.get(smiles_col, "")))
        if mol is None:
            continue
        if name_col and row.get(name_col):
            mol.SetProp("_Name", str(row[name_col]))
        for col in df.columns:
            if col not in (smiles_col, name_col, mol_block_col) and row.get(col):
                mol.SetProp(str(col), str(row[col]))
        writer.write(mol)
        written += 1
    writer.close()


def write_output(
    df: pd.DataFrame,
    path: str | Path | None = None,
    fmt: str = "table",
    max_col_width: int = 40,
    max_rows: int = 50,
    **kwargs,
) -> str | None:
    """Write a DataFrame to the requested format.

    Parameters
    ----------
    df : pd.DataFrame
        Data to write.
    path : str or Path, optional
        Output file path.  ``None`` is only valid when *fmt* is ``"table"``.
    fmt : str
        Output format: ``"table"``, ``"csv"``, ``"tsv"``, ``"json"``,
        ``"parquet"``, or ``"sdf"``.
    max_col_width : int
        Maximum column width in characters for table output (longer values
        are truncated).  Full values are always written to file formats.
    max_rows : int
        Maximum rows to display in table output.

    Returns
    -------
    str or None
        Rich-formatted table string when *fmt* is ``"table"`` and *path* is
        ``None``.  Otherwise ``None``.
    """
    from chemget.utils.logging import get_logger

    logger = get_logger()

    if fmt not in SUPPORTED_FORMATS:
        logger.warning(
            "Unknown format '%s'. Supported: %s. Falling back to CSV.",
            fmt, ", ".join(sorted(SUPPORTED_FORMATS)),
        )
        fmt = "csv"

    if fmt == "table":
        if path is not None:
            # Write table to file as plain text (fallback)
            text = _format_table(df, max_rows=max_rows, max_col_width=max_col_width)
            with open(path, "w") as f:
                f.write(text)
            return None
        return _format_table(df, max_rows=max_rows, max_col_width=max_col_width)

    # All file-based formats
    path = Path(path) if path else Path(f"output.{fmt}")

    writers = {
        "csv": lambda: write_csv(df, path),
        "tsv": lambda: write_csv(df, path, sep="\t"),
        "json": lambda: write_json(df, path),
        "parquet": lambda: write_parquet(df, path),
        "sdf": lambda: write_sdf(df, path, **kwargs),
    }

    writers[fmt]()
    return None


def _format_table(
    df: pd.DataFrame,
    max_rows: int = 50,
    max_col_width: int = 40,
) -> str:
    """Return a rich-formatted table string for terminal display.

    Long text values are truncated to *max_col_width* characters.
    Full values are preserved in the underlying DataFrame.
    """
    from io import StringIO

    from rich.console import Console
    from rich.table import Table

    table = Table(show_header=True, header_style="bold magenta")

    for col in df.columns:
        table.add_column(str(col), overflow="fold")

    n_rows = len(df)
    display_rows = min(n_rows, max_rows)

    for idx in range(display_rows):
        row = df.iloc[idx]
        cells = []
        for col in df.columns:
            val = row[col]
            if val is None:
                cells.append("")
            else:
                s = str(val)
                if len(s) > max_col_width:
                    s = s[: max_col_width - 3] + "..."
                cells.append(s)
        table.add_row(*cells)

    if n_rows > max_rows:
        remaining = n_rows - max_rows
        table.add_row("...", *([f"... ({remaining} more rows)"] * (len(df.columns) - 1)))

    console = Console(file=StringIO(), width=140)
    console.print(table)
    return console.file.getvalue()


def truncate_value(val: Any, max_width: int = 40) -> str:
    """Truncate a value for display, appending ``...`` if too long."""
    if val is None:
        return ""
    s = str(val)
    if len(s) > max_width:
        return s[: max_width - 3] + "..."
    return s
