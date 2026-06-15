"""Convert molecule file formats."""

from __future__ import annotations

from pathlib import Path

import typer

from chemget.io.readers import read_file
from chemget.io.writers import write_output, write_sdf
from chemget.utils.logging import get_logger

logger = get_logger()


def convert(
    input_path: str,
    to_fmt: str = "csv",
    smiles_col: str = "smiles",
    output: str | None = None,
) -> str:
    """Convert a molecule file from one format to another.

    Parameters
    ----------
    input_path : str
        Path to input file.
    to_fmt : str
        Target format: ``csv``, ``tsv``, ``json``, ``parquet``, ``sdf``.
    smiles_col : str
        SMILES column name.
    output : str or None
        Output path.  Auto-generated if not provided.

    Returns
    -------
    str
        Path to the converted output file.
    """
    df = read_file(input_path, smiles_col=smiles_col)

    if output is None:
        p = Path(input_path)
        output = str(p.with_suffix(f".{to_fmt}"))

    if to_fmt == "sdf":
        write_sdf(df, output, smiles_col=smiles_col)
    else:
        write_output(df, output, fmt=to_fmt)

    logger.info(f"Converted {input_path} -> {output} ({len(df)} molecules)")
    return output


# ── CLI registration ─────────────────────────────────────────────────────────

def register(app: typer.Typer) -> None:
    @app.command(name="convert")
    def _cli_convert(
        input_path: str = typer.Argument(..., help="Input file path"),
        to: str = typer.Option("csv", "--to", help="Target format (csv, tsv, json, parquet, sdf)"),
        smiles_col: str = typer.Option("smiles", "--smiles-col", help="SMILES column"),
        output: str | None = typer.Option(None, "--output", "-o", help="Output path"),
    ):
        """Convert molecule file formats."""
        result = convert(input_path=input, to_fmt=to, smiles_col=smiles_col, output=output)
        typer.echo(f"Output: {result}")
