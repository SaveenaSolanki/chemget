"""Cluster molecules using various methods."""

from __future__ import annotations

import numpy as np
import pandas as pd
import typer
from rich.console import Console

from chemget.io.readers import read_file
from chemget.io.writers import write_output
from chemget.utils.logging import get_logger
from chemget.utils.provenance import ProvenanceTracker
from chemget.utils.smiles import mol_from_smiles, morgan_fingerprint

logger = get_logger()


def cluster(
    input_source: str | pd.DataFrame,
    smiles_col: str = "smiles",
    method: str = "butina",
    threshold: float = 0.7,
    n_clusters: int = 10,
    random_seed: int = 42,
    output: str | None = None,
    fmt: str = "table",
) -> pd.DataFrame:
    """Cluster molecules.

    Parameters
    ----------
    input_source : str or pd.DataFrame
        Input molecules.
    smiles_col : str
        SMILES column.
    method : str
        Clustering method: ``butina``, ``kmeans``.
    threshold : float
        Tanimoto distance threshold for Butina clustering.
    n_clusters : int
        Number of clusters for k-means.
    random_seed : int
        Random seed.
    output : str or None
        Output file.
    fmt : str
        Output format.

    Returns
    -------
    pd.DataFrame
        Cluster assignments.
    """
    from rdkit import DataStructs

    tracker = ProvenanceTracker("cluster")
    if isinstance(input_source, str):
        tracker.set_input_file(input_source)
    tracker.set_random_seed(random_seed)
    tracker.set_options(method=method, threshold=threshold, n_clusters=n_clusters)

    if isinstance(input_source, pd.DataFrame):
        df = input_source
    else:
        df = read_file(input_source, smiles_col=smiles_col)

    # Compute fingerprints
    mols = []
    fps = []
    valid_indices = []
    for i, smi in enumerate(df[smiles_col]):
        mol = mol_from_smiles(smi)
        if mol:
            fp = morgan_fingerprint(mol, 2, 2048)
            mols.append(mol)
            fps.append(fp)
            valid_indices.append(i)

    if not fps:
        logger.warning("No valid molecules to cluster.")
        return pd.DataFrame()

    if method == "butina":

        # Distance matrix
        n = len(fps)
        dist_matrix = np.zeros((n, n))
        for i in range(n):
            for j in range(i + 1, n):
                sim = DataStructs.TanimotoSimilarity(fps[i], fps[j])
                dist_matrix[i][j] = 1.0 - sim
                dist_matrix[j][i] = 1.0 - sim

        from rdkit.ML.Cluster import Butina

        # Butina clustering on the distance matrix
        dists = []
        for i in range(1, n):
            for j in range(i):
                dists.append(dist_matrix[i][j])

        clusts = Butina.ClusterData(dists, n, threshold, isDistData=True)
        clusts = Butina.ClusterClustering(clusts, isDistData=True)

        clusters = {}
        for cluster_id, cluster in enumerate(clusts):
            for mol_idx in cluster:
                clusters[mol_idx] = cluster_id

        # Build result
        rows = []
        cluster_sizes = {cid: len(c) for cid, c in enumerate(clusts)}
        for i, idx in enumerate(valid_indices):
            cid = clusters.get(i, -1)
            rows.append({
                "molecule_id": str(df.iloc[idx].get("name", "")),
                "canonical_smiles": df[smiles_col].iloc[idx],
                "cluster_id": cid,
                "cluster_size": cluster_sizes.get(cid, 0),
                "representative": i == list(clusters.keys())[0] if cid != -1 else False,
            })

    elif method == "kmeans":
        from sklearn.cluster import KMeans

        fp_array = np.array([np.array(fp, dtype=np.float32) for fp in fps])
        kmeans = KMeans(n_clusters=min(n_clusters, len(fps)), random_state=random_seed, n_init=10)
        labels = kmeans.fit_predict(fp_array)

        cluster_sizes = pd.Series(labels).value_counts().to_dict()
        rows = []
        for i, idx in enumerate(valid_indices):
            cid = int(labels[i])
            rows.append({
                "molecule_id": str(df.iloc[idx].get("name", "")),
                "canonical_smiles": df[smiles_col].iloc[idx],
                "cluster_id": cid,
                "cluster_size": cluster_sizes.get(cid, 0),
                "representative": i == np.where(labels == cid)[0][0],
            })
    else:
        raise ValueError(f"Unknown method '{method}'. Use 'butina' or 'kmeans'.")

    result = pd.DataFrame(rows)

    if output:
        write_output(result, output, fmt=fmt)
        tracker.set_output_file(str(output))
        logger.info(f"Cluster results written to {output}")

    return result


# ── CLI registration ─────────────────────────────────────────────────────────

def register(app: typer.Typer) -> None:
    @app.command(name="cluster")
    def _cli_cluster(
        ctx: typer.Context,
        input_path: str = typer.Argument(..., help="Input file (.smi, .csv)"),
        smiles_col: str = typer.Option("smiles", "--smiles-col", help="SMILES column"),
        method: str = typer.Option("butina", "--method", "-m", help="Clustering method: butina, kmeans"),
        threshold: float = typer.Option(0.7, "--threshold", "-t", help="Tanimoto distance threshold (Butina)"),
        n_clusters: int = typer.Option(10, "--n-clusters", help="Number of clusters (k-means)"),
        random_seed: int = typer.Option(42, "--seed", help="Random seed"),
        output: str | None = typer.Option(None, "--output", "-o", help="Output file"),
        fmt: str = typer.Option("table", "--format", "-f", help="Output format"),
    ):
        """Cluster molecules."""
        df = cluster(input_source=input_path, smiles_col=smiles_col, method=method,
                     threshold=threshold, n_clusters=n_clusters,
                     random_seed=random_seed, output=output, fmt=fmt)
        if fmt == "table" and output is None and not df.empty:
            console = Console()
            n_clusts = df["cluster_id"].nunique()
            console.print(f"[bold]Clustering complete:[/bold] {len(df)} molecules in {n_clusts} clusters")
            console.print(df.to_string(index=False))
