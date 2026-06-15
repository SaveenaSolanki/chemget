"""ChEMBL Web Resource API adapter."""

from __future__ import annotations

from datetime import datetime, timezone
from typing import Any

import requests

from chemget.config import get_config
from chemget.exceptions import DatabaseError
from chemget.schemas import AssayRecord, BioactivityRecord, MoleculeRecord, TargetRecord
from chemget.utils.cache import get_cache_session


class ChEMBLAdapter:
    """Adapter for the ChEMBL Web Resource API.

    See https://www.ebi.ac.uk/chembl/api/data/docs
    """

    def __init__(self) -> None:
        cfg = get_config()
        self.base_url = cfg.chembl_base_url
        self.timeout = cfg.chembl_timeout
        self.session = get_cache_session("chembl")

    # ── Molecule search ──────────────────────────────────────────────────────

    def search(self, query: str, limit: int = 20) -> list[MoleculeRecord]:
        """Search ChEMBL by name, SMILES, or ChEMBL ID."""
        # If query looks like a ChEMBL ID
        if query.upper().startswith("CHEMBL"):
            record = self._fetch_by_chembl_id(query.upper())
            return [record] if record else []

        # Search by name
        records = self._search_by_name(query, limit)
        if records:
            return records

        # Try as SMILES
        record = self._search_by_smiles(query)
        if record:
            return [record]

        return []

    def info(self, query: str) -> MoleculeRecord | None:
        """Return full metadata for a ChEMBL molecule."""
        return self.resolve(query)

    def resolve(self, query: str) -> MoleculeRecord | None:
        """Resolve a query to a MoleculeRecord via ChEMBL."""
        if query.upper().startswith("CHEMBL"):
            return self._fetch_by_chembl_id(query.upper())
        records = self._search_by_name(query, limit=1)
        if records:
            return records[0]
        return self._search_by_smiles(query)

    # ── Bioactivity ──────────────────────────────────────────────────────────

    def fetch_bioactivity(
        self,
        compound: str = "",
        target: str = "",
        chembl_target_id: str = "",
        activity_type: str = "",
        limit: int = 100,
    ) -> list[BioactivityRecord]:
        """Fetch bioactivity data from ChEMBL.

        At least one of *compound*, *target*, or *chembl_target_id* must be set.
        """
        params: dict[str, Any] = {"limit": min(limit, 1000), "format": "json"}
        if activity_type:
            params["standard_type"] = activity_type
        if chembl_target_id:
            params["target_chembl_id"] = chembl_target_id

        if compound:
            if compound.upper().startswith("CHEMBL"):
                params["molecule_chembl_id"] = compound.upper()
            else:
                # Resolve compound name or SMILES
                mol = self.resolve(compound)
                if mol and mol.chembl_id:
                    params["molecule_chembl_id"] = mol.chembl_id
                else:
                    return []

        if target and not chembl_target_id:
            target_info = self._search_target(target)
            if target_info:
                params["target_chembl_id"] = target_info.get("target_chembl_id", "")

        if "molecule_chembl_id" not in params and "target_chembl_id" not in params:
            return []

        url = f"{self.base_url}/activity"
        resp = self._get(url, params=params)
        if resp is None:
            return []

        data = resp.json()
        activities = data.get("activities", [])
        records = []
        for act in activities:
            records.append(self._record_from_activity(act))
        return records

    def fetch_targets(self, compound: str) -> list[TargetRecord]:
        """Fetch known targets for a compound."""
        if compound.upper().startswith("CHEMBL"):
            mol_id = compound.upper()
        else:
            mol = self.resolve(compound)
            if not mol or not mol.chembl_id:
                return []
            mol_id = mol.chembl_id

        url = f"{self.base_url}/activity"
        params = {"molecule_chembl_id": mol_id, "limit": 100, "format": "json"}
        resp = self._get(url, params=params)
        if resp is None:
            return []

        data = resp.json()
        activities = data.get("activities", [])
        target_map: dict[str, dict[str, Any]] = {}
        for act in activities:
            tgt = act.get("target_chembl_id", "")
            if not tgt:
                continue
            if tgt not in target_map:
                target_map[tgt] = {
                    "target_name": act.get("target_pref_name", ""),
                    "target_gene": act.get("target_gene", ""),  # May not be in activity endpoint
                    "target_type": act.get("target_type", ""),
                    "organism": act.get("organism", ""),
                    "activity_values": [],
                    "pchembl_values": [],
                }
            val = act.get("standard_value")
            if val is not None:
                try:
                    target_map[tgt]["activity_values"].append(float(val))
                except (ValueError, TypeError):
                    pass
            pchembl = act.get("pchembl_value")
            if pchembl is not None:
                try:
                    target_map[tgt]["pchembl_values"].append(float(pchembl))
                except (ValueError, TypeError):
                    pass

        records = []
        for tgt_id, info in target_map.items():
            records.append(TargetRecord(
                compound=compound,
                target_name=info["target_name"],
                target_gene=info["target_gene"],
                chembl_target_id=tgt_id,
                target_type=info["target_type"],
                organism=info["organism"],
                activity_count=len(info["activity_values"]),
                best_activity_value=min(info["activity_values"]) if info["activity_values"] else None,
                best_activity_unit="nM",
                pchembl_value=max(info["pchembl_values"]) if info["pchembl_values"] else None,
                source="ChEMBL",
                uniprot_id="",
            ))
        return records

    def fetch_assays(
        self,
        target: str = "",
        compound: str = "",
        limit: int = 50,
    ) -> list[AssayRecord]:
        """Fetch assay metadata from ChEMBL."""
        params: dict[str, Any] = {"limit": min(limit, 1000), "format": "json"}
        if target:
            if target.upper().startswith("CHEMBL"):
                params["target_chembl_id"] = target.upper()
            else:
                ti = self._search_target(target)
                if ti:
                    params["target_chembl_id"] = ti.get("target_chembl_id", "")
        if compound and compound.upper().startswith("CHEMBL"):
            params["molecule_chembl_id"] = compound.upper()

        url = f"{self.base_url}/assay"
        resp = self._get(url, params=params)
        if resp is None:
            return []

        data = resp.json()
        assays = data.get("assays", [])
        records = []
        for assay in assays:
            records.append(AssayRecord(
                assay_id=assay.get("assay_chembl_id", ""),
                assay_type=assay.get("assay_type", ""),
                assay_description=assay.get("description", ""),
                target_name=assay.get("target_pref_name", ""),
                target_organism=assay.get("target_organism", ""),
                confidence_score=int(assay.get("confidence_score", 0) or 0),
                document_id=assay.get("document_chembl_id", ""),
                source="ChEMBL",
            ))
        return records

    # ── Internals ────────────────────────────────────────────────────────────

    def _fetch_by_chembl_id(self, chembl_id: str) -> MoleculeRecord | None:
        """Fetch a molecule by its ChEMBL ID."""
        url = f"{self.base_url}/molecule/{chembl_id}"
        resp = self._get(url, params={"format": "json"})
        if resp is None:
            return None
        data = resp.json()
        return self._record_from_molecule(data, chembl_id)

    def _search_by_name(self, name: str, limit: int = 20) -> list[MoleculeRecord]:
        """Search molecules by name."""
        url = f"{self.base_url}/molecule"
        params = {"pref_name__iexact": name, "limit": limit, "format": "json"}
        resp = self._get(url, params=params)
        if resp is None:
            return []
        data = resp.json()
        molecules = data.get("molecules", [])
        records = []
        for mol in molecules:
            records.append(self._record_from_molecule(mol, name))
        return records

    def _search_by_smiles(self, smiles: str) -> MoleculeRecord | None:
        """Search molecules by SMILES."""
        url = f"{self.base_url}/molecule"
        params = {"smiles__flexmatch": smiles, "limit": 1, "format": "json"}
        resp = self._get(url, params=params)
        if resp is None:
            return None
        data = resp.json()
        molecules = data.get("molecules", [])
        if not molecules:
            return None
        return self._record_from_molecule(molecules[0], smiles)

    def _search_target(self, query: str) -> dict[str, Any] | None:
        """Search for a target by name or gene."""
        url = f"{self.base_url}/target"
        params = {"pref_name__iexact": query, "limit": 1, "format": "json"}
        resp = self._get(url, params=params)
        if resp is None:
            return None
        data = resp.json()
        targets = data.get("targets", [])
        if not targets:
            # Try component_synonym
            params2 = {"component_synonym__iexact": query, "limit": 1, "format": "json"}
            resp2 = self._get(url, params=params2)
            if resp2 is None:
                return None
            data2 = resp2.json()
            targets = data2.get("targets", [])
            return targets[0] if targets else None
        return targets[0] if targets else None

    def _record_from_molecule(self, data: dict[str, Any], query: str) -> MoleculeRecord:
        """Convert a ChEMBL molecule JSON dict to a MoleculeRecord."""
        # Try to extract PubChem CID from cross-references if available
        pubchem_cid = 0
        xrefs = data.get("cross_references", {})
        if isinstance(xrefs, dict):
            for prefix, val in xrefs.items():
                if "pubchem" in prefix.lower():
                    try:
                        pubchem_cid = int(val)
                    except (ValueError, TypeError):
                        pass

        return MoleculeRecord(
            query=query,
            name=data.get("pref_name", "") or "",
            preferred_name=data.get("pref_name", ""),
            synonyms=data.get("synonyms", []),
            canonical_smiles=data.get("molecule_structures", {}).get("canonical_smiles", ""),
            isomeric_smiles=data.get("molecule_structures", {}).get("canonical_smiles", ""),
            inchikey=data.get("molecule_structures", {}).get("standard_inchi_key", ""),
            inchi=data.get("molecule_structures", {}).get("standard_inchi", ""),
            pubchem_cid=pubchem_cid,
            chembl_id=data.get("molecule_chembl_id", "") or "",
            molecular_formula=data.get("molecule_properties", {}).get("full_molformula", ""),
            molecular_weight=float(data.get("molecule_properties", {}).get("full_mwt", 0) or 0),
            exact_mass=float(data.get("molecule_properties", {}).get("full_mwt", 0) or 0),
            charge=int(data.get("molecule_properties", {}).get("charge", 0) or 0),
            xlogp=float(v) if (v := data.get("molecule_properties", {}).get("logp")) else None,
            tpsa=float(v) if (v := data.get("molecule_properties", {}).get("tpsa")) else None,
            hbd=int(v) if (v := data.get("molecule_properties", {}).get("hbd")) else None,
            hba=int(v) if (v := data.get("molecule_properties", {}).get("hba")) else None,
            heavy_atom_count=int(data.get("molecule_properties", {}).get("heavy_atoms", 0) or 0),
            source="ChEMBL",
            source_url=f"https://www.ebi.ac.uk/chembl/compound_report_card/{data.get('molecule_chembl_id', '')}/",
            retrieval_timestamp=datetime.now(timezone.utc).isoformat(),
        )

    def _record_from_activity(self, data: dict[str, Any]) -> BioactivityRecord:
        """Convert a ChEMBL activity JSON dict to a BioactivityRecord."""
        std_val = data.get("standard_value")
        try:
            standard_value = float(std_val) if std_val is not None else None
        except (ValueError, TypeError):
            standard_value = None

        pchembl = data.get("pchembl_value")
        try:
            pchembl_value = float(pchembl) if pchembl is not None else None
        except (ValueError, TypeError):
            pchembl_value = None

        return BioactivityRecord(
            compound_id=data.get("molecule_chembl_id", ""),
            compound_name=data.get("molecule_pref_name", ""),
            canonical_smiles=data.get("molecule_structures", {}).get("canonical_smiles", ""),
            target_name=data.get("target_pref_name", ""),
            target_gene=data.get("target_gene", ""),
            uniprot_id="",
            assay_id=data.get("assay_chembl_id", ""),
            assay_type=data.get("assay_type", ""),
            assay_description=data.get("assay_description", ""),
            standard_type=data.get("standard_type", ""),
            standard_value=standard_value,
            standard_units=data.get("standard_units", ""),
            pchembl_value=pchembl_value,
            relation=data.get("standard_relation", "="),
            organism=data.get("organism", ""),
            confidence_score=int(data.get("confidence_score", 0) or 0),
            source="ChEMBL",
            retrieval_timestamp=datetime.now(timezone.utc).isoformat(),
        )

    def _get(self, url: str, params: dict[str, Any] | None = None) -> requests.Response | None:
        """Perform a GET request with error handling."""
        try:
            resp = self.session.get(url, params=params, timeout=self.timeout)
            if resp.status_code == 404:
                return None
            resp.raise_for_status()
            return resp
        except requests.exceptions.Timeout:
            raise DatabaseError(f"ChEMBL request timed out: {url}")
        except requests.exceptions.RequestException as e:
            raise DatabaseError(f"ChEMBL request failed: {e}") from e
