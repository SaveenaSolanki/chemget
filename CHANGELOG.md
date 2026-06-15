# Changelog

## 0.1.0rc1 — 2026-06-15

### Phase A: Hardening & UX Fixes

**resolve multi-value options**
- Support both `--to smiles --to inchikey` (repeated flags) and `--to "smiles inchikey"` (space-separated)
- Added tests for both CLI forms and Python API parity → [`test_resolve_multi.py`](tests/test_resolve_multi.py)

**output format handling**
- Centralized output pipeline in `chemget/io/writers.py`
- `table` renders a clean Rich terminal table; truncates long values at 40 chars
- CSV, TSV, JSON, Parquet, SDF all work via a single `write_output()` function
- Tests for all output formats → [`test_output_format.py`](tests/test_output_format.py)

**RDKit warning suppression**
- Replaced all deprecated `GetMorganFingerprintAsBitVect` calls with the recommended `MorganGenerator` API via `morgan_fingerprint()` wrapper
- RDKit stderr logging suppressed at import; `--verbose` restores it
- Invalid molecules reported silently in tables, not on stderr

**unified identifier resolution**
- New `resolve_identifier()` function in `chemget/utils/smiles.py` with clean strategy:
  1. Try valid SMILES → use directly
  2. Check InChIKey pattern → validate
  3. Check numeric (PubChem CID) or "CHEMBL" prefix
  4. Otherwise mark as "name" for database resolution
- Applied to `similar`, `search`, `info`, `resolve`, `target`, `bioactivity`

**cross-source ID mapping**
- PubChem adapter now extracts ChEMBL ID from synonyms
- ChEMBL adapter extracts PubChem CID from cross-references
- Both adapters populate `canonical_smiles`, `isomeric_smiles`, `inchikey`, `pubchem_cid`, `chembl_id`

**terminal output readability**
- Rich table truncates columns at 40 chars (configurable via `--max-col-width`)
- Full values preserved in CSV/JSON/Parquet output
- `test_output_format.py` validates truncation

**stable vs experimental module labels**
- New `chemget/module_registry.py` classifies all 32 modules
- 17 stable, 10 experimental, 1 adapter, 4 skeleton

**CI and QA**
- GitHub Actions CI: install, lint, test, CLI smoke tests, Python API smoke test
- Ruff clean (0 errors)
- 84 unit tests (29 new), all passing

### Phase B: Controlled Feature Development

**bioactivity** — Stable
- Supports query by compound, target, or both
- Harmonized fields (compound_name, target_name, assay_id, pchembl_value, etc.)
- Filtering by activity type, operator, threshold

**target** — Stable  
- Retrieves known targets from ChEMBL
- Summarizes best activity, confidence scores

**split** — Experimental
- Random split, scaffold split, cluster split (falls back to random)
- Reproducible via deterministic seeds

**dataset** — Experimental
- Works end-to-end for ChEMBL target queries
- Standardizes molecules, deduplicates, creates binary labels
- Exports molecules.csv, labels.csv, train/valid/test.csv, provenance.json, dataset_card.json

**embed** — Experimental
- Full backends for `ecfp6` and `rdkit_descriptors`
- Adapter stubs for `cdi` and `chemberta` with clear error messages

**cdi** — Adapter
- Clean error if `chemical_dice` not installed
- Model registry pattern for pluggable backends

**admet** — Experimental
- Placeholder model replaced with registry-based pluggable system
- Clear prediction schema
- Baseline placeholder rules-of-thumb explicitly marked

**report** — Experimental
- Markdown report with molecule info, descriptors, drug-likeness
- Optional full report includes ADMET and targets

### New Tests
- `test_resolve_multi.py` — 7 tests
- `test_output_format.py` — 9 tests
- `test_blind_molecules.py` — 8 tests (aspirin, ibuprofen, caffeine, cyclohexane, ethanol, salt, invalid)

### Documentation
- `STATUS.md` — full module status table with stability labels
- `CHANGELOG.md` — this file
- `README.md` — updated with module classification table
- `KNOWN_LIMITATIONS.md` — added
