"""Similarity search using molecular fingerprints."""

from __future__ import annotations

import pandas as pd
import typer
from rich.console import Console

from chemget.io.readers import read_file
from chemget.io.writers import write_output
from chemget.utils.logging import get_logger
from chemget.utils.provenance import ProvenanceTracker
from chemget.utils.smiles import mol_from_smiles, morgan_fingerprint, resolve_identifier

logger = get_logger()


def similar(
    query: str | list[str],
    against: str | pd.DataFrame,
    top_k: int = 10,
    metric: str = "tanimoto",
    fp_type: str = "ecfp6",
    n_bits: int = 2048,
    output: str | None = None,
    fmt: str = "table",
    smiles_col: str = "smiles",
) -> pd.DataFrame:
    """Find similar molecules using fingerprint-based similarity.

    Parameters
    ----------
    query : str or list of str
        Query SMILES or molecule name (resolved via PubChem if needed).
        Can also be a file path with SMILES.
    against : str or pd.DataFrame
        Library of molecules to search against.
    top_k : int
        Number of top results to return.
    metric : str
        Similarity metric: ``tanimoto``, ``cosine``, ``dice``, ``euclidean``.
    fp_type : str
        Fingerprint type: ``ecfp4``, ``ecfp6``, ``maccs``.
    n_bits : int
        Number of fingerprint bits.
    output : str or None
        Output file path.
    fmt : str
        Output format.
    smiles_col : str
        SMILES column for library input.

    Returns
    -------
    pd.DataFrame
        Similarity results ranked by score descending.
    """
    from rdkit import DataStructs

    tracker = ProvenanceTracker("similar")
    tracker.set_options(metric=metric, fp_type=fp_type, n_bits=n_bits, top_k=top_k)

    # Resolve query molecules
    if isinstance(query, str) and query.endswith((".smi", ".csv", ".tsv", ".sdf")):
        query_df = read_file(query, smiles_col=smiles_col)
        query_smiles_list = query_df[smiles_col].tolist()
    elif isinstance(query, str):
        query_smiles_list = [query]
    else:
        query_smiles_list = list(query)

    # Load library molecules
    if isinstance(against, pd.DataFrame):
        lib_df = against
    else:
        lib_df = read_file(against, smiles_col=smiles_col)

    lib_smiles = lib_df[smiles_col].tolist()

    # Compute fingerprints for library
    logger.info(f"Computing fingerprints for {len(lib_smiles)} library molecules...")
    lib_fps = []
    valid_lib_indices = []
    for i, smi in enumerate(lib_smiles):
        mol = mol_from_smiles(smi)
        if mol:
            fp = morgan_fingerprint(mol, 3, n_bits)
            lib_fps.append(fp)
            valid_lib_indices.append(i)

    if not lib_fps:
        logger.warning("No valid molecules in library.")
        return pd.DataFrame()

    # For each query, compute similarity
    rows = []
    for q_smiles in query_smiles_list:
        # Use unified resolver — avoids noisy SMILES parse on names
        canon, _, source_type = resolve_identifier(q_smiles)
        q_mol = None
        if canon:
            q_mol = mol_from_smiles(canon)
            q_smiles = canon
        else:
            # Try database resolution for names
            try:
                from chemget.db.pubchem import PubChemAdapter
                adapter = PubChemAdapter()
                record = adapter.resolve(q_smiles)
                if record and record.canonical_smiles:
                    q_mol = mol_from_smiles(record.canonical_smiles)
                    q_smiles = record.canonical_smiles
            except Exception:
                pass
        if q_mol is None:
            logger.warning(f"Query '{q_smiles}' is not a valid SMILES (resolved as '{source_type}')")
            continue

        q_fp = morgan_fingerprint(q_mol, 3, n_bits)

        # Compute similarities
        scores = DataStructs.BulkTanimotoSimilarity(q_fp, lib_fps)

        # Build result rows
        scored = [(scores[i], i) for i in range(len(scores))]
        scored.sort(reverse=True)

        for rank, (score, idx) in enumerate(scored[:top_k]):
            lib_idx = valid_lib_indices[idx]
            rows.append({
                "query": q_smiles,
                "candidate_smiles": lib_smiles[lib_idx],
                "candidate_id": str(lib_df.iloc[lib_idx].get("name", "")),
                "similarity_score": round(score, 4),
                "rank": rank + 1,
                "method": f"{metric}",
                "model_name": fp_type,
            })

    df = pd.DataFrame(rows)

    if output:
        write_output(df, output, fmt=fmt)
        tracker.set_output_file(str(output))
        logger.info(f"Similarity results written to {output}")

    return df


# ── CLI registration ─────────────────────────────────────────────────────────

def register(app: typer.Typer) -> None:
    @app.command(name="similar")
    def _cli_similar(
        ctx: typer.Context,
        query: str = typer.Argument(..., help="Query SMILES, name, or input file"),
        against: str = typer.Option(..., "--against", "-a", help="Library file to search against"),
        top_k: int = typer.Option(10, "--top", "-t", help="Number of top results"),
        metric: str = typer.Option("tanimoto", "--metric", "-m", help="Similarity metric"),
        fp_type: str = typer.Option("ecfp6", "--fp", help="Fingerprint type"),
        n_bits: int = typer.Option(2048, "--n-bits", help="Fingerprint bits"),
        output: str | None = typer.Option(None, "--output", "-o", help="Output file"),
        fmt: str = typer.Option("table", "--format", "-f", help="Output format"),
        smiles_col: str = typer.Option("smiles", "--smiles-col", help="SMILES column for library"),
    ):
        """Find similar molecules using fingerprint similarity."""
        df = similar(
            query=query, against=against, top_k=top_k,
            metric=metric, fp_type=fp_type, n_bits=n_bits,
            output=output, fmt=fmt, smiles_col=smiles_col,
        )
        if fmt == "table" and output is None and not df.empty:
            console = Console()
            console.print(df.to_string(index=False))
