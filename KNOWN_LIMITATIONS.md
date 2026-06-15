# Known Limitations

## Database Dependencies
- **search / info / resolve** require PubChem or ChEMBL API access (network)
- **target / bioactivity / assay** require ChEMBL API access (network)
- **dataset** requires ChEMBL API access (network)
- No offline/mirror mode for these modules
- API rate limits may affect batch queries

## Molecular Processing
- **standardize** with `--tautomer-canonicalize` uses InChI round-trip (may alter stereochemistry in edge cases)
- **neutralize** is basic — does not handle zwitterions or complex charge states
- Salt removal heuristic picks the largest fragment by heavy atom count, which may not always be the drug molecule
- Mordred descriptors require `mordredcommunity` (falls back to RDKit)

## Fingerprint & Embedding
- All Morgan fingerprint calls produce a deprecation-free API via `morgan_fingerprint()` wrapper (requires RDKit >= 2023.9)
- **CDI** (ChemicalDice) and **ChemBERTa** embedding backends require external packages not bundled
- Sparse NPZ output format not yet implemented for fingerprints

## Similarity & Clustering
- **similar** only Tanimoto metric is fully tested; cosine and Euclidean stubs exist but need validation
- Butina clustering is O(n²) memory — not suitable for >10k molecules
- **diversity** MaxMin implemented; scaffold diversity not available
- **space** UMAP requires `umap-learn`; no plot output

## Bioactivity
- ChEMBL-only source at this time; no BindingDB, PubChem BioAssay, or DrugBank adapters
- `pchembl_value` may be None for older ChEMBL data
- Activity unit harmonization is basic (no automatic nM conversion from µM, pM, etc.)

## ADMET / Tox
- Placeholder model uses simple MW/logP/TPSA rules — **not suitable for production predictions**
- Model registry supports pluggable backends but only the placeholder is pre-installed
- ADMET-AI and Chemprop adapters are future work

## Dataset
- Hard-coded binary threshold (≤ threshold_nM = active)
- No regression label preparation yet
- Scaffold split may produce imbalanced folds with small datasets

## CLI
- Terminal table output truncates long values at 40 characters (full data in file output)
- No progress bars for database queries (only for local batch operations)
- `--quiet` suppresses progress bars but not error messages

## Testing
- Network-dependent tests require API access and are not run in offline mode
- No GPU-based tests for deep learning embedding backends
