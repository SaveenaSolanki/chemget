"""ADMET prediction model adapters."""

from __future__ import annotations

import pandas as pd

from chemget.models.registry import ModelAdapter, register_adapter


class ADMETPlaceholder(ModelAdapter):
    """Placeholder ADMET predictor that uses simple descriptor-based rules.

    In production, replace this with ADMET-AI, Chemprop, or alternative models.
    """

    name = "admet_placeholder"
    version = "0.1.0"
    description = "Descriptor-based ADMET rule-of-thumb predictions"
    requires_installation: list[str] = ["rdkit"]

    def predict(self, df: pd.DataFrame, tasks: list[str] | None = None, **kwargs) -> pd.DataFrame:
        """Compute simple ADMET rule-of-thumb predictions."""
        from chemget.utils.smiles import compute_basic_descriptors, mol_from_smiles

        all_tasks = tasks or ["bbb", "herg", "dili", "solubility", "lipophilicity"]
        results = []

        for _, row in df.iterrows():
            smiles = row.get("canonical_smiles", row.get("smiles", ""))
            mol = mol_from_smiles(smiles)
            if mol is None:
                for task in all_tasks:
                    results.append({
                        "molecule_id": row.get("name", row.get("molecule_id", "")),
                        "canonical_smiles": smiles,
                        "task": task,
                        "prediction": "error",
                        "value": None,
                        "probability": None,
                        "model_name": self.name,
                        "model_version": self.version,
                        "confidence": None,
                    })
                continue

            desc = compute_basic_descriptors(mol)
            mw = desc["molecular_weight"]
            logp = desc["logp"]
            hbd = desc["hbd"]
            desc["hba"]
            tpsa = desc["tpsa"]
            desc["rotatable_bonds"]

            for task in all_tasks:
                if task == "bbb":
                    # Simple BBB rule: MW < 400, logP < 5, HBD < 3, TPSA < 90
                    pred = "pass" if (mw < 400 and logp < 5 and hbd < 3 and tpsa < 90) else "fail"
                    prob = 0.7 if pred == "pass" else 0.3
                elif task == "herg":
                    # hERG risk: logP > 3.5 or MW > 500
                    pred = "risk" if (logp > 3.5 or mw > 500) else "low_risk"
                    prob = 0.6 if pred == "risk" else 0.4
                elif task == "dili":
                    # DILI concern: high logP + high MW
                    pred = "concern" if (logp > 4 and mw > 450) else "low_concern"
                    prob = 0.5
                elif task == "solubility":
                    # LogS estimate: -0.5 - 0.5*logP
                    logs = -0.5 - 0.5 * logp
                    pred = "soluble" if logs > -4 else "poorly_soluble"
                    prob = None
                elif task == "lipophilicity":
                    pred = f"{logp:.2f}"
                    prob = None
                else:
                    pred = "unknown"
                    prob = None

                results.append({
                    "molecule_id": row.get("name", row.get("molecule_id", "")),
                    "canonical_smiles": smiles,
                    "task": task,
                    "prediction": pred,
                    "value": None,
                    "probability": prob,
                    "model_name": self.name,
                    "model_version": self.version,
                    "confidence": None,
                })

        return pd.DataFrame(results)


# Register on import
register_adapter(ADMETPlaceholder())
