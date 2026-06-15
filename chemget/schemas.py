"""Pydantic schemas for chemget data records."""

from __future__ import annotations

from typing import Any

from pydantic import BaseModel, Field

# ═════════════════════════════════════════════════════════════════════════════
# Molecule identity and metadata
# ═════════════════════════════════════════════════════════════════════════════

class MoleculeRecord(BaseModel):
    """Normalised record for a molecule retrieved from any source."""
    query: str = ""
    rank: int = 0
    name: str = ""
    preferred_name: str | None = None
    synonyms: list[str] = Field(default_factory=list)
    canonical_smiles: str = ""
    isomeric_smiles: str = ""
    inchikey: str = ""
    inchi: str = ""
    pubchem_cid: int = 0
    chembl_id: str = ""
    molecular_formula: str = ""
    molecular_weight: float = 0.0
    exact_mass: float = 0.0
    charge: int = 0
    xlogp: float | None = None
    tpsa: float | None = None
    hbd: int | None = None
    hba: int | None = None
    heavy_atom_count: int = 0
    source: str = ""
    source_url: str = ""
    retrieval_timestamp: str = ""

    model_config = {"from_attributes": True}


# ═════════════════════════════════════════════════════════════════════════════
# Validation and standardisation records
# ═════════════════════════════════════════════════════════════════════════════

class ValidationRecord(BaseModel):
    """Result of a molecule validation check."""
    input_smiles: str = ""
    is_valid: bool = False
    error_reason: str = ""
    parsed_atom_count: int = 0
    parsed_bond_count: int = 0
    sanitized: bool = False
    source: str = ""


class CanonicalizationRecord(BaseModel):
    """Result of SMILES canonicalisation."""
    input_smiles: str = ""
    canonical_smiles: str = ""
    isomeric_smiles: str = ""
    inchikey: str = ""
    valid: bool = False
    error_reason: str = ""


class StandardizationRecord(BaseModel):
    """Result of molecule standardisation."""
    input_smiles: str = ""
    standardized_smiles: str = ""
    canonical_smiles: str = ""
    inchikey: str = ""
    standardization_steps: list[str] = Field(default_factory=list)
    valid: bool = False
    error_reason: str = ""


# ═════════════════════════════════════════════════════════════════════════════
# Descriptor records
# ═════════════════════════════════════════════════════════════════════════════

class BasicDescriptors(BaseModel):
    """Basic RDKit molecular descriptors."""
    molecule_id: str = ""
    canonical_smiles: str = ""
    molecular_weight: float = 0.0
    exact_mass: float = 0.0
    logp: float = 0.0
    tpsa: float = 0.0
    hbd: int = 0
    hba: int = 0
    rotatable_bonds: int = 0
    ring_count: int = 0
    aromatic_ring_count: int = 0
    heavy_atom_count: int = 0
    formal_charge: int = 0
    fraction_csp3: float = 0.0
    qed: float = 0.0


# ═════════════════════════════════════════════════════════════════════════════
# Fingerprint metadata
# ═════════════════════════════════════════════════════════════════════════════

class FingerprintRecord(BaseModel):
    """Metadata about a generated fingerprint."""
    molecule_id: str = ""
    canonical_smiles: str = ""
    fingerprint_type: str = ""
    n_bits: int = 0
    bit_string: str = ""


# ═════════════════════════════════════════════════════════════════════════════
# Scaffold records
# ═════════════════════════════════════════════════════════════════════════════

class ScaffoldRecord(BaseModel):
    """Bemis-Murcko scaffold information."""
    molecule_id: str = ""
    canonical_smiles: str = ""
    murcko_scaffold: str = ""
    scaffold_inchikey: str = ""
    scaffold_frequency: int = 0
    singleton_scaffold: bool = False


# ═════════════════════════════════════════════════════════════════════════════
# Similarity records
# ═════════════════════════════════════════════════════════════════════════════

class SimilarityRecord(BaseModel):
    """Result of a similarity search."""
    query: str = ""
    candidate_smiles: str = ""
    candidate_id: str = ""
    similarity_score: float = 0.0
    rank: int = 0
    method: str = ""
    model_name: str = ""


# ═════════════════════════════════════════════════════════════════════════════
# Bioactivity records
# ═════════════════════════════════════════════════════════════════════════════

class BioactivityRecord(BaseModel):
    """Bioactivity measurement for a compound-target pair."""
    compound_id: str = ""
    compound_name: str | None = ""
    canonical_smiles: str = ""
    target_name: str = ""
    target_gene: str = ""
    uniprot_id: str = ""
    assay_id: str = ""
    assay_type: str = ""
    assay_description: str = ""
    standard_type: str = ""
    standard_value: float | None = None
    standard_units: str = ""
    pchembl_value: float | None = None
    relation: str = "="
    organism: str = ""
    confidence_score: int = 0
    source: str = ""
    retrieval_timestamp: str = ""


class TargetRecord(BaseModel):
    """Known target for a compound."""
    compound: str = ""
    target_name: str = ""
    target_gene: str = ""
    uniprot_id: str = ""
    chembl_target_id: str = ""
    target_type: str = ""
    organism: str = ""
    activity_count: int = 0
    best_activity_value: float | None = None
    best_activity_unit: str = ""
    pchembl_value: float | None = None
    source: str = ""


class AssayRecord(BaseModel):
    """Assay metadata."""
    assay_id: str = ""
    assay_type: str = ""
    assay_description: str = ""
    target_name: str = ""
    target_organism: str = ""
    confidence_score: int = 0
    document_id: str = ""
    publication_year: int | None = None
    source: str = ""


# ═════════════════════════════════════════════════════════════════════════════
# Filter records
# ═════════════════════════════════════════════════════════════════════════════

class FilterRecord(BaseModel):
    """Result of medicinal chemistry filtering."""
    molecule_id: str = ""
    canonical_smiles: str = ""
    filter_name: str = ""
    passed: bool = False
    reason: str = ""


# ═════════════════════════════════════════════════════════════════════════════
# ADMET records
# ═════════════════════════════════════════════════════════════════════════════

class ADMETRecord(BaseModel):
    """ADMET prediction result."""
    molecule_id: str = ""
    canonical_smiles: str = ""
    task: str = ""
    prediction: str = ""
    value: float | None = None
    probability: float | None = None
    model_name: str = ""
    model_version: str = ""
    confidence: float | None = None


# ═════════════════════════════════════════════════════════════════════════════
# Embedding records
# ═════════════════════════════════════════════════════════════════════════════

class EmbeddingRecord(BaseModel):
    """Molecular embedding result."""
    molecule_id: str = ""
    canonical_smiles: str = ""
    model_name: str = ""
    model_version: str = ""
    embedding_dim: int = 0
    failed: bool = False
    error_reason: str = ""


# ═════════════════════════════════════════════════════════════════════════════
# Split records
# ═════════════════════════════════════════════════════════════════════════════

class SplitRecord(BaseModel):
    """Train/validation/test split assignment."""
    molecule_id: str = ""
    canonical_smiles: str = ""
    split: str = ""  # train / valid / test
    fold: int = 0


# ═════════════════════════════════════════════════════════════════════════════
# Cluster records
# ═════════════════════════════════════════════════════════════════════════════

class ClusterRecord(BaseModel):
    """Cluster assignment for a molecule."""
    molecule_id: str = ""
    canonical_smiles: str = ""
    cluster_id: int = -1
    cluster_size: int = 0
    representative: bool = False


# ═════════════════════════════════════════════════════════════════════════════
# Chemical space records
# ═════════════════════════════════════════════════════════════════════════════

class ChemicalSpaceRecord(BaseModel):
    """Projected coordinates for chemical space visualisation."""
    molecule_id: str = ""
    canonical_smiles: str = ""
    x: float = 0.0
    y: float = 0.0
    method: str = ""
    feature_type: str = ""


# ═════════════════════════════════════════════════════════════════════════════
# Provenance record
# ═════════════════════════════════════════════════════════════════════════════

class ProvenanceRecord(BaseModel):
    """Provenance metadata for a module execution."""
    module_name: str = ""
    chemget_version: str = ""
    timestamp: str = ""
    query: str = ""
    input_file: str = ""
    output_file: str = ""
    output_format: str = ""
    database_source: str = ""
    api_endpoint: str = ""
    model_name: str = ""
    model_version: str = ""
    random_seed: int = 0
    options: dict[str, Any] = Field(default_factory=dict)
    dependency_versions: dict[str, str] = Field(default_factory=dict)
    schema_version: str = "chemget-v1"


# ═════════════════════════════════════════════════════════════════════════════
# Dataset card
# ═════════════════════════════════════════════════════════════════════════════

class DatasetCard(BaseModel):
    """Metadata card for an ML-ready dataset."""
    dataset_name: str = ""
    description: str = ""
    target: str = ""
    activity_type: str = ""
    n_molecules: int = 0
    n_targets: int = 0
    n_positives: int = 0
    n_negatives: int = 0
    split_method: str = ""
    train_size: int = 0
    valid_size: int = 0
    test_size: int = 0
    features: list[str] = Field(default_factory=list)
    provenance: ProvenanceRecord | None = None
    creation_date: str = ""


# ═════════════════════════════════════════════════════════════════════════════
# Audit summary
# ═════════════════════════════════════════════════════════════════════════════

class AuditSummary(BaseModel):
    """Quality control summary for a molecule dataset."""
    n_rows: int = 0
    n_valid: int = 0
    n_invalid: int = 0
    n_duplicates: int = 0
    n_unique_inchikeys: int = 0
    n_salt_or_multi_fragment: int = 0
    n_missing_values: dict[str, int] = Field(default_factory=dict)
    molecular_weight_mean: float = 0.0
    molecular_weight_std: float = 0.0
    n_scaffolds: int = 0
    scaffold_singletons: int = 0
    mean_nn_similarity: float | None = None
