"""ADMET predictions for molecules."""

from __future__ import annotations

import pandas as pd
import typer
from rich.console import Console

from chemget.io.readers import iter_smiles_from_input
from chemget.io.writers import write_output
from chemget.models.registry import get_adapter
from chemget.utils.logging import get_logger
from chemget.utils.provenance import ProvenanceTracker
from chemget.utils.smiles import canonicalize_smiles

logger = get_logger()


def admet(
    input_source: str | pd.DataFrame,
    smiles_col: str = "smiles",
    tasks: list[str] | None = None,
    model: str = "admet_placeholder",
    output: str | None = None,
    fmt: str = "table",
) -> pd.DataFrame:
    """Predict ADMET properties for molecules.

    Parameters
    ----------
    input_source : str or pd.DataFrame
        Input molecules.
    smiles_col : str
        SMILES column.
    tasks : list of str, optional
        ADMET tasks: ``bbb``, ``herg``, ``dili``, ``solubility``, ``lipophilicity``, etc.
    model : str
        Model name from the registry.
    output : str or None
        Output file.
    fmt : str
        Output format.

    Returns
    -------
    pd.DataFrame
        ADMET predictions.
    """
    tracker = ProvenanceTracker("admet")
    if isinstance(input_source, str):
        tracker.set_input_file(input_source)
    tracker.set_model(model)
    tracker.set_options(tasks=tasks)

    adapter = get_adapter(model)
    if adapter is None:
        raise ValueError(f"Unknown model '{model}'. Available: {[m['name'] for m in get_adapter('')]}")

    if not adapter.check_installed():
        raise ImportError(
            f"Model '{model}' requires: {adapter.requires_installation}. "
            f"Status: {adapter.health_check()}"
        )

    # Build input DataFrame with canonical SMILES
    rows = []
    for smiles, name in iter_smiles_from_input(input_source, smiles_col):
        canon, _, valid = canonicalize_smiles(smiles)
        if not valid:
            canon = smiles
        rows.append({"canonical_smiles": canon, "name": name})

    input_df = pd.DataFrame(rows)

    # Run prediction
    results = adapter.predict(input_df, tasks=tasks)

    if output:
        write_output(results, output, fmt=fmt)
        tracker.set_output_file(str(output))
        logger.info(f"ADMET results written to {output}")

    return results


# ── CLI registration ─────────────────────────────────────────────────────────

def register(app: typer.Typer) -> None:
    @app.command(name="admet")
    def _cli_admet(
        ctx: typer.Context,
        input_path: str = typer.Argument(..., help="Input file (.smi, .csv)"),
        smiles_col: str = typer.Option("smiles", "--smiles-col", help="SMILES column"),
        tasks: list[str] | None = typer.Option(None, "--tasks", help="ADMET tasks (comma-separated)"),
        model: str = typer.Option("admet_placeholder", "--model", "-m", help="Model name"),
        output: str | None = typer.Option(None, "--output", "-o", help="Output file"),
        fmt: str = typer.Option("table", "--format", "-f", help="Output format"),
    ):
        """Predict ADMET properties for molecules."""
        df = admet(
            input_source=input_path, smiles_col=smiles_col,
            tasks=tasks, model=model,
            output=output, fmt=fmt,
        )
        if fmt == "table" and output is None and not df.empty:
            console = Console()
            console.print(df.to_string(index=False))
