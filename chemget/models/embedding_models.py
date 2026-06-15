"""Molecular embedding model adapters."""

from __future__ import annotations

import numpy as np
import pandas as pd

from chemget.models.registry import ModelAdapter, register_adapter


class ECFP6Embedding(ModelAdapter):
    """ECFP6 (Morgan radius 3) fingerprint as an embedding."""

    name = "ecfp6"
    version = "0.1.0"
    description = "ECFP6 (Morgan fingerprint, radius 3, 2048 bits)"
    requires_installation: list[str] = ["rdkit"]

    def predict(self, df: pd.DataFrame, n_bits: int = 2048, **kwargs) -> pd.DataFrame:
        """Compute ECFP6 fingerprints as embedding vectors."""
        from rdkit import Chem

        from chemget.utils.smiles import morgan_fingerprint

        rows = []
        for _, row in df.iterrows():
            smiles = row.get("canonical_smiles", row.get("smiles", ""))
            mol_id = row.get("name", row.get("molecule_id", ""))
            mol = Chem.MolFromSmiles(smiles)
            if mol is None:
                rows.append({"molecule_id": mol_id, "canonical_smiles": smiles,
                             "failed": True, "error_reason": "Invalid SMILES",
                             "embedding": None})
                continue
            try:
                fp = morgan_fingerprint(mol, 3, n_bits)
                arr = np.array(fp, dtype=np.float32)
                rows.append({"molecule_id": mol_id, "canonical_smiles": smiles,
                             "failed": False, "error_reason": "", "embedding": arr})
            except Exception as e:
                rows.append({"molecule_id": mol_id, "canonical_smiles": smiles,
                             "failed": True, "error_reason": str(e), "embedding": None})

        # Expand embedding column to named columns
        result_rows = []
        for r in rows:
            if r["embedding"] is not None:
                base = {"molecule_id": r["molecule_id"],
                        "canonical_smiles": r["canonical_smiles"],
                        "failed": False, "error_reason": ""}
                for i, val in enumerate(r["embedding"]):
                    base[f"emb_{i}"] = val
                result_rows.append(base)
            else:
                result_rows.append(r)

        return pd.DataFrame(result_rows)


class RDKitDescriptorsEmbedding(ModelAdapter):
    """RDKit basic descriptors as an embedding vector."""

    name = "rdkit_descriptors"
    version = "0.1.0"
    description = "13 basic RDKit molecular descriptors as features"
    requires_installation: list[str] = ["rdkit"]

    def predict(self, df: pd.DataFrame, **kwargs) -> pd.DataFrame:
        """Compute descriptor vectors."""
        from chemget.utils.smiles import compute_basic_descriptors, mol_from_smiles

        desc_cols = [
            "molecular_weight", "exact_mass", "logp", "tpsa", "hbd", "hba",
            "rotatable_bonds", "ring_count", "aromatic_ring_count",
            "heavy_atom_count", "formal_charge", "fraction_csp3", "qed",
        ]

        rows = []
        for _, row in df.iterrows():
            smiles = row.get("canonical_smiles", row.get("smiles", ""))
            mol_id = row.get("name", row.get("molecule_id", ""))
            mol = mol_from_smiles(smiles)
            if mol is None:
                rows.append({"molecule_id": mol_id, "canonical_smiles": smiles,
                             "failed": True, "error_reason": "Invalid SMILES"})
                continue
            try:
                desc = compute_basic_descriptors(mol)
                base = {"molecule_id": mol_id, "canonical_smiles": smiles,
                        "failed": False, "error_reason": ""}
                for col in desc_cols:
                    base[col] = desc.get(col, 0.0)
                rows.append(base)
            except Exception as e:
                rows.append({"molecule_id": mol_id, "canonical_smiles": smiles,
                             "failed": True, "error_reason": str(e)})
        return pd.DataFrame(rows)


class CDIPlaceholder(ModelAdapter):
    """Placeholder adapter for ChemicalDice (CDI) embeddings.

    CDI requires the ``chemical_dice`` package.  See:
    https://github.com/whitead/chemical-dice
    """

    name = "cdi"
    version = "0.1.0"
    description = "ChemicalDice (CDI) embedding (placeholder)"
    requires_installation: list[str] = ["chemical_dice"]

    def predict(self, df: pd.DataFrame, **kwargs) -> pd.DataFrame:
        """Compute CDI embeddings if the package is installed."""
        if not self.check_installed():
            rows = []
            for _, row in df.iterrows():
                smiles = row.get("canonical_smiles", row.get("smiles", ""))
                mol_id = row.get("name", row.get("molecule_id", ""))
                rows.append({
                    "molecule_id": mol_id,
                    "canonical_smiles": smiles,
                    "failed": True,
                    "error_reason": "ChemicalDice package not installed. "
                                    "Run: pip install chemical_dice",
                })
            return pd.DataFrame(rows)

        try:
            import chemical_dice
        except ImportError:
            rows = []
            for _, row in df.iterrows():
                rows.append({
                    "molecule_id": row.get("name", row.get("molecule_id", "")),
                    "canonical_smiles": row.get("canonical_smiles", row.get("smiles", "")),
                    "failed": True,
                    "error_reason": "ChemicalDice import failed",
                })
            return pd.DataFrame(rows)

        # If installed, use it
        return self._compute_cdi(df, chemical_dice)

    def _compute_cdi(self, df: pd.DataFrame, cdi_module) -> pd.DataFrame:
        """Run CDI embeddings on the dataframe."""
        rows = []
        for _, row in df.iterrows():
            smiles = row.get("canonical_smiles", row.get("smiles", ""))
            mol_id = row.get("name", row.get("molecule_id", ""))
            try:
                emb = cdi_module.get_embedding(smiles)
                arr = np.array(emb, dtype=np.float32)
                base = {"molecule_id": mol_id, "canonical_smiles": smiles,
                        "failed": False, "error_reason": ""}
                for i, val in enumerate(arr):
                    base[f"emb_{i}"] = val
                rows.append(base)
            except Exception as e:
                rows.append({"molecule_id": mol_id, "canonical_smiles": smiles,
                             "failed": True, "error_reason": str(e)})
        return pd.DataFrame(rows)


class ChembertaPlaceholder(ModelAdapter):
    """Placeholder adapter for ChemBERTa embeddings.

    Requires ``transformers`` and the ChemBERTa model.
    """

    name = "chemberta"
    version = "0.1.0"
    description = "ChemBERTa embedding (placeholder)"
    requires_installation: list[str] = ["transformers", "torch"]

    def predict(self, df: pd.DataFrame, **kwargs) -> pd.DataFrame:
        """Compute ChemBERTa embeddings if available."""
        if not self.check_installed():
            rows = []
            for _, row in df.iterrows():
                rows.append({
                    "molecule_id": row.get("name", row.get("molecule_id", "")),
                    "canonical_smiles": row.get("canonical_smiles", row.get("smiles", "")),
                    "failed": True,
                    "error_reason": "transformers/torch not installed. "
                                    "Run: pip install transformers torch",
                })
            return pd.DataFrame(rows)

        rows = []
        for _, row in df.iterrows():
            rows.append({
                "molecule_id": row.get("name", row.get("molecule_id", "")),
                "canonical_smiles": row.get("canonical_smiles", row.get("smiles", "")),
                "failed": True,
                "error_reason": "ChemBERTa adapter not fully wired. "
                                "Set up model path in config.",
            })
        return pd.DataFrame(rows)


# Register on import
register_adapter(ECFP6Embedding())
register_adapter(RDKitDescriptorsEmbedding())
register_adapter(CDIPlaceholder())
register_adapter(ChembertaPlaceholder())
