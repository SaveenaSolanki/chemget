"""Robust molecule standardization."""

from __future__ import annotations

import pandas as pd
import typer
from rich.console import Console

from chemget.io.readers import iter_smiles_from_input
from chemget.io.writers import write_output
from chemget.utils.logging import get_logger
from chemget.utils.provenance import ProvenanceTracker
from chemget.utils.smiles import standardize_smiles

logger = get_logger()


def standardize(
    input_source: str | pd.DataFrame,
    smiles_col: str = "smiles",
    remove_salts: bool = False,
    largest_fragment: bool = False,
    neutralize: bool = False,
    tautomer_canonicalize: bool = False,
    deduplicate: bool = False,
    deduplicate_by: str = "inchikey",
    output: str | None = None,
    fmt: str = "table",
) -> pd.DataFrame:
    """Apply robust molecule standardization.

    Parameters
    ----------
    input_source : str or pd.DataFrame
        Path to molecule file or DataFrame.
    smiles_col : str
        SMILES column name.
    remove_salts : bool
        Remove salt fragments.
    largest_fragment : bool
        Keep the largest fragment.
    neutralize : bool
        Neutralize charges.
    tautomer_canonicalize : bool
        Apply tautomer canonicalization via InChI round-trip.
    deduplicate : bool
        Remove duplicate molecules.
    deduplicate_by : str
        Column to deduplicate by (``'inchikey'`` or ``'canonical_smiles'``).
    output : str or None
        Output file path.
    fmt : str
        Output format.

    Returns
    -------
    pd.DataFrame
        Standardization results.
    """
    tracker = ProvenanceTracker("standardize")
    if isinstance(input_source, str):
        tracker.set_input_file(input_source)
    tracker.set_options(
        remove_salts=remove_salts,
        largest_fragment=largest_fragment,
        neutralize=neutralize,
        tautomer_canonicalize=tautomer_canonicalize,
        deduplicate=deduplicate,
    )

    rows = []
    for smiles, name in iter_smiles_from_input(input_source, smiles_col):
        std_smi, inchikey, valid, error = standardize_smiles(
            smiles,
            remove_salts=remove_salts,
            largest_fragment=largest_fragment,
            neutralize=neutralize,
            tautomer_canonicalize=tautomer_canonicalize,
        )
        rows.append({
            "input_smiles": smiles,
            "name": name,
            "standardized_smiles": std_smi,
            "canonical_smiles": std_smi,
            "inchikey": inchikey,
            "standardization_steps": error,
            "valid": valid,
            "error_reason": error if not valid else "",
        })

    df = pd.DataFrame(rows)

    # Deduplicate
    if deduplicate and not df.empty:
        key_col = "inchikey" if deduplicate_by == "inchikey" and "inchikey" in df.columns else "standardized_smiles"
        df = df.drop_duplicates(subset=[key_col], keep="first")
        logger.info(f"Deduplicated: {len(rows) - len(df)} duplicates removed")

    if output:
        write_output(df, output, fmt=fmt)
        tracker.set_output_file(str(output))
        logger.info(f"Standardization results written to {output}")

    return df


# ── CLI registration ─────────────────────────────────────────────────────────

def register(app: typer.Typer) -> None:
    @app.command(name="standardize")
    def _cli_standardize(
        ctx: typer.Context,
        input_path: str = typer.Argument(..., help="Input file (.smi, .csv, .sdf)"),
        smiles_col: str = typer.Option("smiles", "--smiles-col", help="SMILES column"),
        remove_salts: bool = typer.Option(False, "--remove-salts", help="Remove salt fragments"),
        largest_fragment: bool = typer.Option(False, "--largest-fragment", help="Keep largest fragment"),
        neutralize: bool = typer.Option(False, "--neutralize", help="Neutralize charges"),
        tautomer_canonicalize: bool = typer.Option(False, "--tautomer-canonicalize", help="Canonicalize tautomers"),
        deduplicate: bool = typer.Option(False, "--deduplicate", help="Remove duplicates"),
        deduplicate_by: str = typer.Option("inchikey", "--deduplicate-by", help="Column to deduplicate by"),
        output: str | None = typer.Option(None, "--output", "-o", help="Output file"),
        fmt: str = typer.Option("table", "--format", "-f", help="Output format"),
    ):
        """Standardize molecules (remove salts, neutralize, canonicalize)."""
        df = standardize(
            input_source=input_path,
            smiles_col=smiles_col,
            remove_salts=remove_salts,
            largest_fragment=largest_fragment,
            neutralize=neutralize,
            tautomer_canonicalize=tautomer_canonicalize,
            deduplicate=deduplicate,
            deduplicate_by=deduplicate_by,
            output=output,
            fmt=fmt,
        )
        if fmt == "table" and output is None:
            console = Console()
            valid_count = df["valid"].sum()
            console.print(f"[bold]Standardization complete:[/bold] {valid_count}/{len(df)} valid")
            console.print(df.to_string(index=False))
