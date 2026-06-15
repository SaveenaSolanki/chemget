"""Convert between molecular identifiers."""

from __future__ import annotations

import pandas as pd
import typer
from rich.console import Console

from chemget.db.chembl import ChEMBLAdapter
from chemget.db.pubchem import PubChemAdapter
from chemget.exceptions import ChemGetError
from chemget.io.readers import read_file
from chemget.io.writers import write_output
from chemget.utils.logging import get_logger
from chemget.utils.provenance import ProvenanceTracker

logger = get_logger()


def resolve(
    query: str | pd.DataFrame,
    to: list[str] | None = None,
    source: str = "pubchem",
    output: str | None = None,
    fmt: str = "table",
    smiles_col: str = "smiles",
) -> pd.DataFrame:
    """Convert between molecular identifiers.

    Parameters
    ----------
    query : str or pd.DataFrame
        Molecule name, SMILES, InChIKey, CID, or a DataFrame/file path.
    to : list of str, optional
        Target identifier types, e.g. ``['smiles', 'inchikey', 'pubchem', 'chembl']``.
    source : str
        Database to use for resolution.
    output : str or None
        Output file path.
    fmt : str
        Output format.
    smiles_col : str
        Column name when input is a CSV.

    Returns
    -------
    pd.DataFrame
        Resolved identifiers.
    """
    tracker = ProvenanceTracker("resolve")
    tracker.set_query(str(query)[:100])
    tracker.set_database_source(source)
    tracker.set_options(to=to)

    targets = to or ["canonical_smiles", "inchikey", "pubchem_cid", "chembl_id"]

    # Build column mapping for output selection
    col_map = {
        "smiles": "canonical_smiles",
        "canonical_smiles": "canonical_smiles",
        "isomeric_smiles": "isomeric_smiles",
        "inchikey": "inchikey",
        "inchi": "inchi",
        "pubchem": "pubchem_cid",
        "pubchem_cid": "pubchem_cid",
        "cid": "pubchem_cid",
        "chembl": "chembl_id",
        "chembl_id": "chembl_id",
        "all": "__all__",
    }

    wanted_cols = []
    for t in targets:
        if t in col_map:
            wanted_cols.append(col_map[t])
        else:
            wanted_cols.append(t)

    all_cols = "all" in targets or "__all__" in wanted_cols

    if isinstance(query, pd.DataFrame):
        queries = query
        id_col = smiles_col
        df_input = queries
    elif isinstance(query, str) and query.endswith((".csv", ".tsv", ".parquet", ".json", ".smi")):
        df_input = read_file(query, smiles_col=smiles_col)
        id_col = smiles_col
    else:
        # Single query string
        df_input = pd.DataFrame([{"query": query}])
        id_col = "query"

    try:
        if source.lower() == "pubchem":
            adapter = PubChemAdapter()
        elif source.lower() == "chembl":
            adapter = ChEMBLAdapter()
        else:
            raise ValueError(f"Unknown source: {source}")

        rows = []
        for _, row in df_input.iterrows():
            q = str(row.get(id_col, row.get("query", "")))
            record = adapter.resolve(q)
            if record is None:
                rows.append({col: "" for col in ["canonical_smiles", "isomeric_smiles",
                                                  "inchikey", "inchi", "pubchem_cid",
                                                  "chembl_id"]})
            else:
                rows.append(record.model_dump())

    except ChemGetError as e:
        logger.error(f"Resolution failed: {e}")
        return pd.DataFrame()

    df = pd.DataFrame(rows)

    # Select only requested columns
    if not all_cols and wanted_cols:
        available = [c for c in wanted_cols if c in df.columns]
        if available:
            df = df[available]

    if output:
        write_output(df, output, fmt=fmt)
        tracker.set_output_file(str(output))
        logger.info(f"Results written to {output}")

    return df


# ── CLI registration ─────────────────────────────────────────────────────────

def register(app: typer.Typer) -> None:
    @app.command(name="resolve")
    def _cli_resolve(
        ctx: typer.Context,
        query: str = typer.Argument(..., help="Molecule name, SMILES, or input file path"),
        to: list[str] | None = typer.Option(None,
                                                "--to", "-t",
                                                help="Target identifier types.  Use multiple times: --to smiles --to inchikey"),
        source: str = typer.Option("pubchem", "--source", "-s", help="Database: pubchem or chembl"),
        output: str | None = typer.Option(None, "--output", "-o", help="Output file"),
        fmt: str = typer.Option("table", "--format", "-f", help="Output format (table, csv, json, parquet)"),
        smiles_col: str = typer.Option("smiles", "--smiles-col", help="SMILES column for CSV input"),
    ):
        """Convert between molecular identifiers."""
        # Support both --to smiles --to inchikey (list) and --to "smiles inchikey" (space-separated)
        if to is None or len(to) == 0:
            to_list = ["smiles", "inchikey", "pubchem", "chembl"]
        elif len(to) == 1 and " " in to[0]:
            to_list = [t.strip() for t in to[0].split() if t.strip()]
        else:
            to_list = [t.strip() for t in to if t.strip()]

        from chemget.io.writers import write_output as _write
        df = resolve(
            query=query,
            to=to_list,
            source=source,
            output=output,
            fmt=fmt,
            smiles_col=smiles_col,
        )
        if output is None and not df.empty:
            if fmt == "table":
                table_str = _write(df, fmt="table", max_col_width=50)
                console = Console()
                console.print(table_str)
            else:
                console = Console()
                console.print(df.to_string(index=False))
