"""PubChem PUG REST API adapter."""

from __future__ import annotations

import urllib.parse
from datetime import datetime, timezone
from typing import Any

import requests

from chemget.config import get_config
from chemget.exceptions import DatabaseError, MoleculeNotFoundError
from chemget.schemas import MoleculeRecord
from chemget.utils.cache import get_cache_session


class PubChemAdapter:
    """Adapter for the PubChem PUG REST API.

    See https://pubchem.ncbi.nlm.nih.gov/docs/pug-rest
    """

    def __init__(self) -> None:
        cfg = get_config()
        self.base_url = cfg.pubchem_base_url
        self.timeout = cfg.pubchem_timeout
        self.api_key = cfg.pubchem_api_key
        self.session = get_cache_session("pubchem")

    # ── Public API ───────────────────────────────────────────────────────────

    def search(self, query: str, limit: int = 20) -> list[MoleculeRecord]:
        """Search PubChem by name/synonym."""
        try:
            cid = self._name_to_cid(query)
        except MoleculeNotFoundError:
            # Try SMILES or InChIKey
            try:
                cid = self._smiles_to_cid(query)
            except MoleculeNotFoundError:
                return []
        if cid is None:
            return []
        record = self._fetch_record(cid, source=f"PubChem search({query})")
        return [record] if record else []

    def info(self, query: str) -> MoleculeRecord | None:
        """Return full metadata for a PubChem compound."""
        return self.resolve(query, to=["all"])

    def resolve(
        self,
        query: str,
        to: list[str] | None = None,
    ) -> MoleculeRecord | None:
        """Resolve a query to a MoleculeRecord."""
        cid = self._any_to_cid(query)
        if cid is None:
            return None
        return self._fetch_record(cid, source=f"PubChem resolve({query})")

    # ── CID resolution ───────────────────────────────────────────────────────

    def _name_to_cid(self, name: str) -> int | None:
        """Convert a chemical name to PubChem CID via PUG REST."""
        url = f"{self.base_url}/compound/name/{urllib.parse.quote(name)}/cids/JSON"
        resp = self._get(url)
        if resp.status_code != 200:
            return None
        data = resp.json()
        cids = data.get("IdentifierList", {}).get("CID", [])
        return int(cids[0]) if cids else None

    def _smiles_to_cid(self, smiles: str) -> int | None:
        """Convert a SMILES to PubChem CID."""
        url = f"{self.base_url}/compound/smiles/{urllib.parse.quote(smiles)}/cids/JSON"
        resp = self._get(url)
        if resp.status_code != 200:
            return None
        data = resp.json()
        cids = data.get("IdentifierList", {}).get("CID", [])
        return int(cids[0]) if cids else None

    def _inchikey_to_cid(self, inchikey: str) -> int | None:
        """Convert an InChIKey to PubChem CID."""
        url = f"{self.base_url}/compound/inchikey/{urllib.parse.quote(inchikey)}/cids/JSON"
        resp = self._get(url)
        if resp.status_code != 200:
            return None
        data = resp.json()
        cids = data.get("IdentifierList", {}).get("CID", [])
        return int(cids[0]) if cids else None

    def _any_to_cid(self, query: str) -> int | None:
        """Try to resolve *query* to a CID using any available method."""
        # Already a CID?
        if query.isdigit():
            return int(query)

        # Try name
        cid = self._name_to_cid(query)
        if cid:
            return cid

        # Try SMILES
        cid = self._smiles_to_cid(query)
        if cid:
            return cid

        # Try InChIKey (starts with XXXXXXXX)
        if len(query) >= 14 and query.count("-") == 2:
            cid = self._inchikey_to_cid(query)
            if cid:
                return cid

        return None

    # ── Record fetching ──────────────────────────────────────────────────────

    def _fetch_record(self, cid: int, source: str = "PubChem") -> MoleculeRecord | None:
        """Fetch a MoleculeRecord for a given CID."""
        try:
            props = self._fetch_properties(cid)
            synonyms = self._fetch_synonyms(cid)
        except Exception as e:
            raise DatabaseError(f"Failed to fetch PubChem CID {cid}: {e}") from e

        if not props:
            return None

        # Try to cross-reference ChEMBL ID from synonyms
        chembl_id = _extract_chembl_from_synonyms(synonyms) if synonyms else ""

        return MoleculeRecord(
            query=str(cid),
            rank=0,
            name=props.get("Title", ""),
            preferred_name=props.get("Title", ""),
            synonyms=synonyms or [],
            canonical_smiles=props.get("SMILES", props.get("CanonicalSMILES", "")),
            isomeric_smiles=props.get("ConnectivitySMILES", props.get("IsomericSMILES", "")),
            inchikey=props.get("InChIKey", ""),
            inchi=props.get("InChI", ""),
            pubchem_cid=cid,
            chembl_id=chembl_id,
            molecular_formula=props.get("MolecularFormula", ""),
            molecular_weight=float(props.get("MolecularWeight", 0) or 0),
            exact_mass=float(props.get("ExactMass", 0) or 0),
            charge=int(props.get("Charge", 0) or 0),
            xlogp=float(props["XLogP"]) if props.get("XLogP") not in (None, "") else None,
            tpsa=float(props["TPSA"]) if props.get("TPSA") not in (None, "") else None,
            hbd=int(props["HBondDonorCount"]) if props.get("HBondDonorCount") else None,
            hba=int(props["HBondAcceptorCount"]) if props.get("HBondAcceptorCount") else None,
            heavy_atom_count=int(props.get("HeavyAtomCount", 0) or 0),
            source=source,
            source_url=f"https://pubchem.ncbi.nlm.nih.gov/compound/{cid}",
            retrieval_timestamp=datetime.now(timezone.utc).isoformat(),
        )

    def _fetch_properties(self, cid: int) -> dict[str, Any]:
        """Fetch compound properties from PubChem."""
        prop_names = (
            "Title,CanonicalSMILES,IsomericSMILES,InChI,InChIKey,"
            "MolecularFormula,MolecularWeight,ExactMass,"
            "Charge,XLogP,TPSA,HBondDonorCount,HBondAcceptorCount,"
            "HeavyAtomCount"
        )
        url = f"{self.base_url}/compound/cid/{cid}/property/{prop_names}/JSON"
        resp = self._get(url)
        if resp.status_code != 200:
            return {}
        data = resp.json()
        props_list = data.get("PropertyTable", {}).get("Properties", [])
        return props_list[0] if props_list else {}

    def _fetch_synonyms(self, cid: int) -> list[str]:
        """Fetch synonyms for a compound."""
        url = f"{self.base_url}/compound/cid/{cid}/synonyms/JSON"
        resp = self._get(url)
        if resp.status_code != 200:
            return []
        data = resp.json()
        syn_list = data.get("InformationList", {}).get("Information", [])
        return syn_list[0].get("Synonym", []) if syn_list else []

    def _get(self, url: str, **kwargs) -> requests.Response:
        """Perform a GET request with configured timeouts and API key."""
        params = {}
        if self.api_key:
            params["api_key"] = self.api_key
        try:
            resp = self.session.get(
                url, params=params, timeout=self.timeout, **kwargs
            )
            if resp.status_code == 404:
                raise MoleculeNotFoundError(f"Not found: {url}")
            resp.raise_for_status()
            return resp
        except requests.exceptions.Timeout:
            raise DatabaseError(f"PubChem request timed out: {url}")
        except requests.exceptions.RequestException as e:
            raise DatabaseError(f"PubChem request failed: {e}") from e


def _extract_chembl_from_synonyms(synonyms: list[str]) -> str:
    """Search PubChem synonyms for a ChEMBL ID (e.g. CHEMBL25)."""
    import re
    for syn in synonyms:
        m = re.match(r"^CHEMBL\d+", syn.strip())
        if m:
            return m.group()
    return ""
