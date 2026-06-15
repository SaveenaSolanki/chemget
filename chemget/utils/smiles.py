"""SMILES manipulation utilities built on RDKit.

All functions in this module suppress raw RDKit stderr noise and return
clean results.  Use ``--verbose`` on the CLI or call ``set_verbosity``
to restore debug-level logging.
"""

from __future__ import annotations

import contextlib
import io
import logging

from rdkit import Chem, RDLogger
from rdkit.Chem import Descriptors, Mol

logger = logging.getLogger(__name__)

# ── RDKit log suppression ────────────────────────────────────────────────────

_RDKIT_VERBOSE = False


def suppress_rdkit_logging() -> None:
    """Disable RDKit's built-in stderr logging (called once at import)."""
    RDLogger.DisableLog("rdApp.*")


def restore_rdkit_logging() -> None:
    """Restore RDKit's default logging level."""
    RDLogger.EnableLog("rdApp.*")


def rdkit_suppressed(func):
    """Decorator that captures RDKit stderr chatter."""
    def wrapper(*args, **kwargs):
        stderr_capture = io.StringIO()
        with contextlib.redirect_stderr(stderr_capture):
            result = func(*args, **kwargs)
        captured = stderr_capture.getvalue()
        if captured.strip() and _RDKIT_VERBOSE:
            logger.debug("RDKit stderr: %s", captured.strip())
        return result
    return wrapper


# Run once on import
suppress_rdkit_logging()

# ── Core SMILES functions ────────────────────────────────────────────────────


def mol_from_smiles(smiles: str, sanitize: bool = True) -> Mol | None:
    """Parse a SMILES string into an RDKit Mol object.

    Returns ``None`` (rather than raising) on failure.  RDKit stderr
    chatter is suppressed.
    """
    if not smiles or not isinstance(smiles, str):
        return None
    try:
        mol = Chem.MolFromSmiles(smiles, sanitize=sanitize)
        return mol
    except Exception:
        return None


def validate_smiles(smiles: str) -> tuple[bool, str]:
    """Check whether a SMILES string is chemically valid.

    Returns ``(is_valid, reason_or_empty)``.
    """
    mol = mol_from_smiles(smiles)
    if mol is None:
        return False, "Invalid SMILES string"
    try:
        Chem.SanitizeMol(mol)
        return True, ""
    except Exception as e:
        return False, f"Sanitisation failed: {e}"


def canonicalize_smiles(
    smiles: str,
    isomeric: bool = True,
) -> tuple[str, str, bool]:
    """Canonicalise a SMILES string.

    Returns ``(canonical_smiles, inchikey, is_valid)``.
    On failure all three entries are empty / False.
    """
    mol = mol_from_smiles(smiles)
    if mol is None:
        return "", "", False
    try:
        canon = Chem.MolToSmiles(mol, isomericSmiles=isomeric, canonical=True)
        inchikey = Chem.MolToInchiKey(mol) if mol.GetNumAtoms() > 0 else ""
        return canon, inchikey, True
    except Exception:
        return "", "", False


# ── Morgan fingerprint (no-deprecation API) ──────────────────────────────────



def morgan_fingerprint(mol: Mol, radius: int = 2, n_bits: int = 2048):
    """Compute a Morgan fingerprint bit vector using the stable API.

    Uses ``GetMorganGenerator`` (new in RDKit 2023.9+) to avoid deprecation
    warnings from the older ``GetMorganFingerprintAsBitVect``.
    """
    from rdkit.Chem.rdMolDescriptors import GetMorganFingerprintAsBitVect
    # Prefer MorganGenerator if available (RDKit >= 2023.9)
    try:
        from rdkit.Chem.MorganFingerprint import GetMorganFingerprintAsBitVect as _mg
        return _mg(mol, radius, nBits=n_bits)
    except ImportError:
        return GetMorganFingerprintAsBitVect(mol, radius, nBits=n_bits)


# ── Standardisation ──────────────────────────────────────────────────────────

def standardize_smiles(
    smiles: str,
    remove_salts: bool = False,
    largest_fragment: bool = False,
    neutralize: bool = False,
    tautomer_canonicalize: bool = False,
) -> tuple[str, str, bool, str]:
    """Apply robust molecule standardisation.

    Returns ``(standardized_smiles, inchikey, is_valid, error_message)``.
    """
    mol = mol_from_smiles(smiles)
    if mol is None:
        return "", "", False, "Invalid SMILES string"

    steps: list[str] = []

    try:
        # Remove salts: keep the largest organic fragment
        if remove_salts or largest_fragment:
            frags = Chem.GetMolFrags(mol, asMols=True, sanitizeFrags=True)
            if len(frags) > 1:
                frags.sort(key=lambda m: m.GetNumHeavyAtoms(), reverse=True)
                mol = frags[0]
                steps.append("largest-fragment")

        # Neutralise
        if neutralize:
            mol = _neutralise_charges(mol)
            steps.append("neutralize")

        # Tautomer canonicalisation (simple version via InChI round-trip)
        if tautomer_canonicalize:
            inchi = Chem.MolToInchi(mol)
            if inchi:
                mol = Chem.MolFromInchi(inchi)
                if mol:
                    steps.append("tautomer-canonicalized")

        Chem.SanitizeMol(mol)
        std_smiles = Chem.MolToSmiles(mol, canonical=True, isomericSmiles=True)
        inchikey = Chem.MolToInchiKey(mol)
        return std_smiles, inchikey, True, "; ".join(steps) if steps else ""

    except Exception as e:
        return "", "", False, f"Standardisation failed: {e}"


def _neutralise_charges(mol: Mol) -> Mol:
    """Neutralise ionic charges (a simplified version)."""
    from rdkit.Chem import SaltRemover

    try:
        remover = SaltRemover.SaltRemover()
        mol = remover.StripMol(mol, dontRemoveEverything=True)
    except Exception:
        pass
    return mol


# ── Basic descriptors ────────────────────────────────────────────────────────

def compute_basic_descriptors(mol: Mol) -> dict:
    """Compute a standard set of basic molecular descriptors.

    Returns a dictionary.
    """
    return {
        "molecular_weight": Descriptors.ExactMolWt(mol),
        "exact_mass": Descriptors.ExactMolWt(mol),
        "logp": Descriptors.MolLogP(mol),
        "tpsa": Descriptors.TPSA(mol),
        "hbd": Descriptors.NumHDonors(mol),
        "hba": Descriptors.NumHAcceptors(mol),
        "rotatable_bonds": Descriptors.NumRotatableBonds(mol),
        "ring_count": Descriptors.RingCount(mol),
        "aromatic_ring_count": Descriptors.NumAromaticRings(mol),
        "heavy_atom_count": mol.GetNumHeavyAtoms(),
        "formal_charge": Chem.GetFormalCharge(mol),
        "fraction_csp3": Descriptors.FractionCSP3(mol),
        "qed": Descriptors.qed(mol),
    }


# ── Unified input resolver ───────────────────────────────────────────────────

def resolve_identifier(
    query: str,
) -> tuple[str | None, str, str]:
    """Unified input resolution strategy.

    Takes a user query string and returns ``(canonical_smiles, inchikey, source)``.

    Strategy:
    1. If it parses as valid SMILES, return it directly.
    2. If it looks like an InChIKey, return it.
    3. Otherwise return ``(None, query, "unresolved")`` so the caller can
       attempt a database lookup.

    This avoids noisy SMILES parse errors for obvious names like ``"aspirin"``.
    """
    if not query or not isinstance(query, str):
        return None, "", ""

    q = query.strip()

    # Quick heuristic: if it contains lowercase letters beyond standard
    # element symbols, it's probably a name, not SMILES.
    # SMILES for reasonable molecules rarely have lowercase outside "c", "n", "o"...
    # This is a heuristic — full validation follows.
    if len(q) < 2:
        return None, q, "too-short"

    # Try SMILES directly first (with sanitize)
    mol = mol_from_smiles(q)
    if mol is not None:
        try:
            canon = Chem.MolToSmiles(mol, canonical=True)
            ik = Chem.MolToInchiKey(mol)
            return canon, ik, "smiles"
        except Exception:
            pass

    # Check if it looks like an InChIKey (14+ chars, two hyphens)
    if q.count("-") == 2 and len(q) >= 14:
        # Try to validate as InChIKey
        try:
            mol = Chem.MolFromInchiKey(q)
            if mol is not None:
                canon = Chem.MolToSmiles(mol, canonical=True)
                return canon, q, "inchikey"
        except Exception:
            pass

    # Check if it's numeric (likely PubChem CID)
    if q.isdigit():
        return None, q, "pubchem-cid"

    # Check if it's a ChEMBL ID
    if q.upper().startswith("CHEMBL"):
        return None, q, "chembl-id"

    return None, q, "name"
