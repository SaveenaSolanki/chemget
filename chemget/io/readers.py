"""File readers for chemical data."""

from __future__ import annotations

from collections.abc import Iterator
from pathlib import Path
from typing import Any

import pandas as pd


def read_smiles(path: str | Path) -> pd.DataFrame:
    """Read a SMILES file (one SMILES per line, optionally with names).

    Supports:
    - ``SMILES name`` (space-separated)
    - ``SMILES\tname`` (tab-separated)
    - ``SMILES`` (just SMILES, unnamed)
    """
    rows: list[dict[str, str]] = []
    path = Path(path)
    with open(path) as f:
        for line in f:
            line = line.strip()
            if not line or line.startswith("#"):
                continue
            parts = line.split("\t")
            if len(parts) == 1:
                parts = line.split()
            smiles = parts[0].strip()
            name = (parts[1].strip() if len(parts) > 1 else "") if len(parts) > 1 else ""
            rows.append({"smiles": smiles, "name": name})
    return pd.DataFrame(rows)


def read_csv(path: str | Path, **kwargs) -> pd.DataFrame:
    """Read a CSV file with pandas."""
    return pd.read_csv(path, **kwargs)


def read_sdf(path: str | Path) -> pd.DataFrame:
    """Read an SDF file using RDKit.

    Returns a DataFrame with columns ``smiles``, ``name``, and any
    SDF properties found.
    """
    from rdkit import Chem

    supplier = Chem.SDMolSupplier(str(path))
    rows: list[dict[str, Any]] = []
    for mol in supplier:
        if mol is None:
            continue
        record = {
            "smiles": Chem.MolToSmiles(mol),
            "name": mol.GetProp("_Name") if mol.HasProp("_Name") else "",
        }
        for prop in mol.GetPropNames():
            record[prop] = mol.GetProp(prop)
        rows.append(record)
    return pd.DataFrame(rows)


def read_mol(path: str | Path) -> pd.DataFrame:
    """Read a single MOL file."""
    from rdkit import Chem

    mol = Chem.MolFromMolFile(str(path))
    if mol is None:
        return pd.DataFrame(columns=["smiles", "name"])
    smiles = Chem.MolToSmiles(mol)
    return pd.DataFrame([{"smiles": smiles, "name": Path(path).stem}])


def read_file(path: str | Path, smiles_col: str = "smiles", **kwargs) -> pd.DataFrame:
    """Auto-detect format and read a chemical file.

    Supported extensions: ``.smi``, ``.csv``, ``.tsv``, ``.txt``, ``.sdf``, ``.mol``.
    """
    path = Path(path)
    ext = path.suffix.lower()

    if ext == ".smi" or ext == ".txt":
        return read_smiles(path)
    elif ext == ".csv":
        return read_csv(path, **kwargs)
    elif ext == ".tsv":
        return read_csv(path, sep="\t", **kwargs)
    elif ext == ".sdf":
        return read_sdf(path)
    elif ext == ".mol":
        return read_mol(path)
    elif ext == ".parquet":
        return pd.read_parquet(path)
    elif ext in (".json",):
        return pd.read_json(path)
    else:
        # Try CSV as default
        try:
            return read_csv(path, **kwargs)
        except Exception:
            try:
                return read_smiles(path)
            except Exception as e:
                raise ValueError(
                    f"Cannot read file '{path}': unsupported extension '{ext}' "
                    f"and fallbacks failed. Supported: .smi, .csv, .tsv, .txt, .sdf, .mol"
                ) from e


def iter_smiles_from_input(
    input_source: str | Path | pd.DataFrame | list[str],
    smiles_col: str = "smiles",
) -> Iterator[tuple[str, str]]:
    """Iterate over (smiles, name/ID) pairs from various input types."""
    if isinstance(input_source, pd.DataFrame):
        df = input_source
        id_col = _find_id_col(df, smiles_col)
        for _, row in df.iterrows():
            yield (str(row[smiles_col]), str(row.get(id_col, "")) if id_col else "")
    elif isinstance(input_source, (str, Path)):
        path = Path(input_source)
        if path.suffix.lower() in (".csv", ".tsv", ".parquet", ".json"):
            df = read_file(str(path), smiles_col=smiles_col)
            yield from iter_smiles_from_input(df, smiles_col)
        else:
            df = read_smiles(path)
            for _, row in df.iterrows():
                yield (str(row["smiles"]), str(row.get("name", "")))
    elif isinstance(input_source, list):
        for i, smi in enumerate(input_source):
            yield (smi, str(i))
    else:
        raise TypeError(f"Unsupported input type: {type(input_source)}")


def _find_id_col(df: pd.DataFrame, smiles_col: str) -> str | None:
    """Heuristically find an identifier column."""
    for candidate in ("name", "id", "ID", "molecule_id", "compound_id"):
        if candidate in df.columns and candidate != smiles_col:
            return candidate
    available = [c for c in df.columns if c != smiles_col]
    return available[0] if available else None


def molecule_count(input_source: str | Path | pd.DataFrame | list[str]) -> int:
    """Return the number of molecules in an input source without loading fully."""
    if isinstance(input_source, pd.DataFrame):
        return len(input_source)
    elif isinstance(input_source, list):
        return len(input_source)
    path = Path(input_source)
    if path.suffix.lower() in (".csv", ".tsv", ".parquet", ".json"):
        return len(read_file(str(path)))
    else:
        count = 0
        with open(path) as f:
            for line in f:
                if line.strip() and not line.startswith("#"):
                    count += 1
        return count
