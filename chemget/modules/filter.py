"""Medicinal chemistry filtering of molecules."""

from __future__ import annotations

import pandas as pd
import typer
from rich.console import Console

from chemget.io.readers import iter_smiles_from_input
from chemget.io.writers import write_output
from chemget.utils.logging import get_logger
from chemget.utils.provenance import ProvenanceTracker
from chemget.utils.smiles import compute_basic_descriptors, mol_from_smiles

logger = get_logger()


def filter_molecules(
    input_source: str | pd.DataFrame,
    smiles_col: str = "smiles",
    lipinski: bool = False,
    veber: bool = False,
    ghose: bool = False,
    lead_like: bool = False,
    pains: bool = False,
    qed_threshold: float | None = None,
    output: str | None = None,
    fmt: str = "table",
) -> pd.DataFrame:
    """Apply medicinal chemistry filters to molecules.

    Parameters
    ----------
    input_source : str or pd.DataFrame
        Path to molecule file or DataFrame.
    smiles_col : str
        SMILES column.
    lipinski : bool
        Apply Lipinski Rule of Five.
    veber : bool
        Apply Veber rules.
    ghose : bool
        Apply Ghose filter.
    lead_like : bool
        Apply lead-likeness rules.
    pains : bool
        Filter PAINS substructures.
    qed_threshold : float, optional
        Minimum QED value.
    output : str or None
        Output file.
    fmt : str
        Output format.

    Returns
    -------
    pd.DataFrame
        Filter results with pass/fail per filter and final status.
    """

    tracker = ProvenanceTracker("filter")
    if isinstance(input_source, str):
        tracker.set_input_file(input_source)
    tracker.set_options(
        lipinski=lipinski, veber=veber, ghose=ghose,
        lead_like=lead_like, pains=pains, qed_threshold=qed_threshold,
    )

    rows = []
    for smiles, name in iter_smiles_from_input(input_source, smiles_col):
        mol = mol_from_smiles(smiles)
        if mol is None:
            rows.append({
                "molecule_id": name,
                "canonical_smiles": smiles,
                "filter_name": "overall",
                "passed": False,
                "reason": "Invalid SMILES",
            })
            continue

        filters_passed = []
        filters_failed = []

        try:
            desc = compute_basic_descriptors(mol)
            mw = desc["molecular_weight"]
            logp = desc["logp"]
            hbd = desc["hbd"]
            hba = desc["hba"]
            qed = desc["qed"]
            rot = desc["rotatable_bonds"]
            tpsa = desc["tpsa"]
        except Exception as e:
            rows.append({
                "molecule_id": name, "canonical_smiles": smiles,
                "filter_name": "overall", "passed": False,
                "reason": f"Descriptor computation failed: {e}",
            })
            continue

        # Lipinski
        if lipinski:
            lip_violations = 0
            if mw > 500:
                lip_violations += 1
            if logp > 5:
                lip_violations += 1
            if hbd > 5:
                lip_violations += 1
            if hba > 10:
                lip_violations += 1
            lip_pass = lip_violations <= 1
            (filters_passed if lip_pass else filters_failed).append(
                ("Lipinski", f"MW={mw:.0f}, logP={logp:.1f}, HBD={hbd}, HBA={hba}")
            )

        # Veber
        if veber:
            veber_pass = rot <= 10 and tpsa <= 140
            (filters_passed if veber_pass else filters_failed).append(
                ("Veber", f"RotB={rot}, TPSA={tpsa:.0f}")
            )

        # Ghose
        if ghose:
            ghose_pass = (160 <= mw <= 480) and (-0.4 <= logp <= 5.6) and (20 <= hba <= 70)
            (filters_passed if ghose_pass else filters_failed).append(
                ("Ghose", f"MW={mw:.0f}, logP={logp:.1f}, HBA={hba}")
            )

        # Lead-like
        if lead_like:
            lead_pass = mw <= 450 and logp <= 4.5 and hbd <= 5 and hba <= 8
            (filters_passed if lead_pass else filters_failed).append(
                ("Lead-like", f"MW={mw:.0f}, logP={logp:.1f}, HBD={hbd}, HBA={hba}")
            )

        # QED
        if qed_threshold is not None:
            qed_pass = qed >= qed_threshold
            (filters_passed if qed_pass else filters_failed).append(
                ("QED", f"QED={qed:.3f} >= {qed_threshold}")
            )

        # PAINS
        if pains:
            pains_pass = not _has_pains(mol)
            (filters_passed if pains_pass else filters_failed).append(
                ("PAINS", "PAINS substructure detected" if not pains_pass else "No PAINS")
            )

        # Overall pass: all requested filters passed
        overall = len(filters_failed) == 0
        reason = "; ".join(f"{name}: {detail}" for name, detail in filters_passed + filters_failed)

        rows.append({
            "molecule_id": name,
            "canonical_smiles": smiles,
            "filter_name": "overall",
            "passed": overall,
            "reason": reason,
        })

    df = pd.DataFrame(rows)

    if output:
        write_output(df, output, fmt=fmt)
        tracker.set_output_file(str(output))
        logger.info(f"Filter results written to {output}")

    return df


def _has_pains(mol) -> bool:
    """Check for PAINS substructures using built-in RDKit filter."""
    from rdkit.Chem.FilterCatalog import FilterCatalog, FilterCatalogParams
    params = FilterCatalogParams()
    params.AddCatalog(FilterCatalogParams.FilterCatalogs.PAINS_A)
    catalog = FilterCatalog(params)
    return catalog.HasMatch(mol)


# ── CLI registration ─────────────────────────────────────────────────────────

def register(app: typer.Typer) -> None:
    @app.command("filter")
    def filter_cmd(
        ctx: typer.Context,
        input_path: str = typer.Argument(..., help="Input file (.smi, .csv)"),
        smiles_col: str = typer.Option("smiles", "--smiles-col", help="SMILES column"),
        lipinski: bool = typer.Option(False, "--lipinski", help="Apply Lipinski Rule of Five"),
        veber: bool = typer.Option(False, "--veber", help="Apply Veber rules"),
        ghose: bool = typer.Option(False, "--ghose", help="Apply Ghose filter"),
        lead_like: bool = typer.Option(False, "--lead-like", help="Apply lead-likeness"),
        pains: bool = typer.Option(False, "--pains", help="Filter PAINS substructures"),
        qed_threshold: float | None = typer.Option(None, "--qed", help="Minimum QED threshold"),
        output: str | None = typer.Option(None, "--output", "-o", help="Output file"),
        fmt: str = typer.Option("table", "--format", "-f", help="Output format"),
    ):
        """Apply medicinal chemistry filters."""
        df = filter_molecules(
            input_source=input_path, smiles_col=smiles_col,
            lipinski=lipinski, veber=veber, ghose=ghose,
            lead_like=lead_like, pains=pains, qed_threshold=qed_threshold,
            output=output, fmt=fmt,
        )
        if fmt == "table" and output is None and not df.empty:
            console = Console()
            passed = df["passed"].sum()
            console.print(f"[bold]Filter results:[/bold] {passed}/{len(df)} passed")
            console.print(df.to_string(index=False))
