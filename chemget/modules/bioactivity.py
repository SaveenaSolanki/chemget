"""Retrieve compound-target bioactivity data."""

from __future__ import annotations

import pandas as pd
import typer
from rich.console import Console

from chemget.db.chembl import ChEMBLAdapter
from chemget.exceptions import ChemGetError
from chemget.io.writers import write_output
from chemget.utils.logging import get_logger
from chemget.utils.provenance import ProvenanceTracker

logger = get_logger()


def bioactivity(
    compound: str = "",
    target: str = "",
    chembl_target: str = "",
    activity_type: str = "",
    operator: str = "",
    max_nm: float | None = None,
    limit: int = 100,
    source: str = "chembl",
    output: str | None = None,
    fmt: str = "table",
) -> pd.DataFrame:
    """Retrieve bioactivity data for a compound-target pair.

    Parameters
    ----------
    compound : str
        Compound name, SMILES, or ChEMBL ID.
    target : str
        Target name or gene symbol.
    chembl_target : str
        ChEMBL target ID (e.g. ``CHEMBL203``).
    activity_type : str
        Type of activity (e.g. ``IC50``, ``Ki``, ``Kd``).
    operator : str
        Relation operator (``<``, ``>``, ``=``).
    max_nm : float, optional
        Maximum activity value in nM.
    limit : int
        Max results.
    source : str
        Database (``'chembl'`` only).
    output : str or None
        Output file.
    fmt : str
        Output format.

    Returns
    -------
    pd.DataFrame
        Bioactivity measurements.
    """
    tracker = ProvenanceTracker("bioactivity")
    tracker.set_query(f"{compound} vs {target or chembl_target}")
    tracker.set_database_source(source)
    tracker.set_options(activity_type=activity_type, max_nm=max_nm)

    if source.lower() != "chembl":
        raise ValueError(f"Bioactivity queries require source='chembl', got '{source}'")

    try:
        adapter = ChEMBLAdapter()
        records = adapter.fetch_bioactivity(
            compound=compound,
            target=target,
            chembl_target_id=chembl_target,
            activity_type=activity_type,
            limit=limit,
        )
    except ChemGetError as e:
        logger.error(f"Bioactivity query failed: {e}")
        return pd.DataFrame()

    df = pd.DataFrame([r.model_dump() for r in records])

    # Filter by operator and value if requested
    if max_nm is not None and not df.empty and "standard_value" in df.columns:
        if operator in ("<", "<=", ""):
            df = df[df["standard_value"].astype(float, errors="ignore").fillna(float("inf")) <= max_nm]
        elif operator == ">":
            df = df[df["standard_value"].astype(float, errors="ignore").fillna(0) > max_nm]
        elif operator == ">=":
            df = df[df["standard_value"].astype(float, errors="ignore").fillna(0) >= max_nm]
        elif operator == "=":
            df = df[df["standard_value"].astype(float, errors="ignore") == max_nm]

    if output:
        write_output(df, output, fmt=fmt)
        tracker.set_output_file(str(output))
        logger.info(f"Bioactivity results written to {output}")

    return df


# ── CLI registration ─────────────────────────────────────────────────────────

def register(app: typer.Typer) -> None:
    @app.command(name="bioactivity")
    def _cli_bioactivity(
        ctx: typer.Context,
        compound: str = typer.Argument("", help="Compound name, SMILES, or ChEMBL ID (positional, optional)"),
        compound_opt: str = typer.Option("", "--compound", "-c", help="Compound name, SMILES, or ChEMBL ID (explicit flag)"),
        target: str = typer.Option("", "--target", "-t", help="Target name or gene"),
        chembl_target: str = typer.Option("", "--chembl-target", help="ChEMBL target ID"),
        activity_type: str = typer.Option("", "--activity", "-a", help="Activity type (IC50, Ki, Kd)"),
        operator: str = typer.Option("<", "--operator", help="Inequality operator"),
        max_nm: float | None = typer.Option(None, "--max-nm", help="Max activity in nM"),
        limit: int = typer.Option(100, "--limit", "-l", help="Max results"),
        source: str = typer.Option("chembl", "--source", "-s", help="Database (chembl)"),
        output: str | None = typer.Option(None, "--output", "-o", help="Output file"),
        fmt: str = typer.Option("table", "--format", "-f", help="Output format"),
    ):
        """Retrieve compound-target bioactivity data."""
        # Prefer --compound flag value if set; fall back to positional argument
        resolved_compound = compound_opt if compound_opt else compound
        df = bioactivity(
            compound=resolved_compound, target=target,
            chembl_target=chembl_target,
            activity_type=activity_type,
            operator=operator, max_nm=max_nm,
            limit=limit, source=source,
            output=output, fmt=fmt,
        )
        if fmt == "table" and output is None and not df.empty:
            console = Console()
            console.print(df.to_string(index=False))
