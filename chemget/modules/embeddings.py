"""Unified molecular embedding interface."""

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


def embed(
    input_source: str | pd.DataFrame,
    smiles_col: str = "smiles",
    model: str = "ecfp6",
    output: str | None = None,
    fmt: str = "parquet",
) -> pd.DataFrame:
    """Generate molecular embeddings using a registered model.

    Parameters
    ----------
    input_source : str or pd.DataFrame
        Input molecules.
    smiles_col : str
        SMILES column.
    model : str
        Model name from the registry (``ecfp6``, ``rdkit_descriptors``, ``cdi``, ``chemberta``).
    output : str or None
        Output file.
    fmt : str
        Output format.

    Returns
    -------
    pd.DataFrame
        Embeddings with molecule metadata.
    """
    tracker = ProvenanceTracker("embed")
    if isinstance(input_source, str):
        tracker.set_input_file(input_source)
    tracker.set_model(model)

    adapter = get_adapter(model)
    if adapter is None:
        available = [m["name"] for m in __import__("chemget.models.registry",
                                                    fromlist=["list_models"]).list_models()]
        raise ValueError(f"Unknown model '{model}'. Available: {available}")

    # Build canonical SMILES input
    rows = []
    for smiles, name in iter_smiles_from_input(input_source, smiles_col):
        canon, _, valid = canonicalize_smiles(smiles)
        if not valid:
            canon = smiles
        rows.append({"canonical_smiles": canon, "name": name})

    input_df = pd.DataFrame(rows)
    result = adapter.predict(input_df)

    if output:
        write_output(result, output, fmt=fmt)
        tracker.set_output_file(str(output))
        logger.info(f"Embeddings written to {output}")

    return result


# ── CLI registration ─────────────────────────────────────────────────────────

def register(app: typer.Typer) -> None:
    @app.command(name="embed")
    def _cli_embed(
        ctx: typer.Context,
        input_path: str = typer.Argument(..., help="Input file (.smi, .csv)"),
        smiles_col: str = typer.Option("smiles", "--smiles-col", help="SMILES column"),
        model: str = typer.Option("ecfp6", "--model", "-m", help="Embedding model"),
        output: str | None = typer.Option(None, "--output", "-o", help="Output file"),
        fmt: str = typer.Option("parquet", "--format", "-f", help="Output format"),
    ):
        """Generate molecular embeddings."""
        df = embed(
            input_source=input_path, smiles_col=smiles_col,
            model=model, output=output, fmt=fmt,
        )
        if fmt in ("table",) and output is None and not df.empty:
            console = Console()
            n_ok = (~df.get("failed", pd.Series([True]))).sum()
            console.print(f"[bold]Embeddings generated:[/bold] {n_ok} molecules via '{model}'")
            console.print(df[[c for c in df.columns if not c.startswith("emb_")]].to_string(index=False))
