"""Predict toxicity endpoints (skeleton).

Uses the ADMET placeholder model for initial toxicity predictions.
In production, plug in dedicated Tox21 / DeepTox / ADMET-AI models.
"""

from __future__ import annotations

import pandas as pd
import typer

from chemget.modules.admet import admet as _admet
from chemget.utils.logging import get_logger

logger = get_logger()

TOX_TASKS = ["ames", "herg", "dili", "hepatotoxicity", "carcinogenicity"]


def tox(
    input_source: str | pd.DataFrame,
    smiles_col: str = "smiles",
    tasks: list[str] | None = None,
    model: str = "admet_placeholder",
    output: str | None = None,
    fmt: str = "table",
) -> pd.DataFrame:
    """Predict toxicity endpoints for molecules.

    Parameters are the same as :func:`admet`, defaulting to toxicity-related tasks.
    """
    return _admet(
        input_source=input_source,
        smiles_col=smiles_col,
        tasks=tasks or TOX_TASKS,
        model=model,
        output=output,
        fmt=fmt,
    )


# ── CLI registration ─────────────────────────────────────────────────────────

def register(app: typer.Typer) -> None:
    @app.command(name="tox")
    def _cli_tox(
        input_path: str = typer.Argument(..., help="Input file (.smi, .csv)"),
        smiles_col: str = typer.Option("smiles", "--smiles-col", help="SMILES column"),
        tasks: list[str] | None = typer.Option(None, "--tasks", help="Toxicity tasks"),
        model: str = typer.Option("admet_placeholder", "--model", "-m", help="Model name"),
        output: str | None = typer.Option(None, "--output", "-o", help="Output file"),
        fmt: str = typer.Option("table", "--format", "-f", help="Output format"),
    ):
        """Predict toxicity endpoints for molecules."""
        df = tox(input_source=input_path, smiles_col=smiles_col,
                 tasks=tasks, model=model, output=output, fmt=fmt)
        if fmt == "table" and output is None and not df.empty:
            from rich.console import Console
            console = Console()
            console.print(df.to_string(index=False))
