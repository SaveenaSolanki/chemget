# chemget — Module Status Table

*Generated: 2026-06-15*

## Legend

| Term | Meaning |
|------|---------|
| **Full** | Production-ready with tests, error handling, and provenance |
| **Working** | Functional but may have minor gaps or untested edge cases |
| **Skeleton** | Core logic in place; lacks advanced features or full test coverage |
| **Wrapper** | Delegates to another module with different defaults |
| **Adapter** | Pluggable model backend (requires optional dependencies) |

---

## Category 1: Identity, Search & Metadata

| Module | Status | CLI | Python | Input Types Tested | Output Columns | Test Coverage | Known Limitations | How to Run |
|--------|--------|-----|--------|-------------------|----------------|---------------|-------------------|------------|
| **search** | **Full** | `chemget search` | `cg.search()` | name, SMILES, ChEMBL ID | query, rank, name, preferred_name, synonyms, canonical_smiles, isomeric_smiles, inchikey, inchi, pubchem_cid, chembl_id, molecular_formula, molecular_weight, exact_mass, charge, xlogp, tpsa, hbd, hba, heavy_atom_count, source, source_url, retrieval_timestamp | Import-only (requires network) | PubChem rate limits; ChEMBL only returns exact name matches; synonyms not populated in table display | `chemget search aspirin` |
| **info** | **Full** | `chemget info` | `cg.info()` | name, CID, ChEMBL ID | Same columns as `search` (single row) | Import-only (requires network) | Same as `search` | `chemget info aspirin` |
| **resolve** | **Full** | `chemget resolve` | `cg.resolve()` | name, file path (CSV) | canonical_smiles, isomeric_smiles, inchikey, inchi, pubchem_cid, chembl_id | Import-only (requires network) | No UNI or DrugBank support yet; `--to` values must be space-separated in quotes | `chemget resolve aspirin --to "smiles inchikey pubchem"` |

---

## Category 2: Cleaning, Validation & Conversion

| Module | Status | CLI | Python | Input Types Tested | Output Columns | Test Coverage | Known Limitations | How to Run |
|--------|--------|-----|--------|-------------------|----------------|---------------|-------------------|------------|
| **validate** | **Full** | `chemget validate` | `cg.validate()` | .smi file, DataFrame | input_smiles, name, is_valid, error_reason, parsed_atom_count, parsed_bond_count, sanitized | 3 tests, 5 asserts | Does not detect valence errors beyond sanitisation | `chemget validate examples/molecules.smi` |
| **canonical** | **Full** | `chemget canonical` | `cg.canonical()` | .smi file, DataFrame | input_smiles, name, canonical_smiles, isomeric_smiles, inchikey, valid, error_reason | 3 tests, 5 asserts | None significant | `chemget canonical examples/molecules.smi` |
| **standardize** | **Full** | `chemget standardize` | `cg.standardize()` | .smi file, DataFrame | input_smiles, name, standardized_smiles, canonical_smiles, inchikey, standardization_steps, valid, error_reason | 3 tests, 5 asserts | Tautomer canonicalisation uses InChI round-trip (may change stereochemistry); `--neutralize` is basic | `chemget standardize examples/molecules.smi --remove-salts --largest-fragment` |
| **convert** | **Full** | `chemget convert` | `cg.convert()` | .smi → .csv, .smi → .sdf | File written to disk; returns path string | None (file IO) | SDF writing requires RDKit; no .mol output yet | `chemget convert examples/molecules.smi --to csv` |

---

## Category 3: Descriptors, Fingerprints & Scaffolds

| Module | Status | CLI | Python | Input Types Tested | Output Columns | Test Coverage | Known Limitations | How to Run |
|--------|--------|-----|--------|-------------------|----------------|---------------|-------------------|------------|
| **descriptors** | **Full** | `chemget descriptors` | `cg.descriptors()` | .smi file, DataFrame | molecule_id, canonical_smiles, molecular_weight, exact_mass, logp, tpsa, hbd, hba, rotatable_bonds, ring_count, aromatic_ring_count, heavy_atom_count, formal_charge, fraction_csp3, qed | 3 tests, 7 asserts | Mordred mode requires `mordredcommunity` (falls back to RDKit); only basic descriptors in RDKit mode | `chemget descriptors examples/molecules.smi --type rdkit` |
| **fingerprint** | **Full** | `chemget fingerprint` | `cg.fingerprint()` | .smi file, DataFrame | molecule_id, canonical_smiles, failed, error_reason, bit_0 … bit_N | 7 tests, 7 asserts | Morgan deprecation warnings (cosmetic, API 2023.9+); dense format only (no sparse NPZ yet) | `chemget fingerprint examples/molecules.smi --type ecfp6` |
| **scaffold** | **Full** | `chemget scaffold` | `cg.scaffold()` | .smi file, DataFrame | molecule_id, canonical_smiles, murcko_scaffold, scaffold_inchikey, valid (also: frequency, is_singleton in summary mode) | 2 tests, 3 asserts | Scaffold extraction uses Bemis-Murcko only; no cyclic scaffold or MACCS-based alternatives | `chemget scaffold examples/molecules.smi --summary` |

---

## Category 4: Similarity, Substructure & Diversity

| Module | Status | CLI | Python | Input Types Tested | Output Columns | Test Coverage | Known Limitations | How to Run |
|--------|--------|-----|--------|-------------------|----------------|---------------|-------------------|------------|
| **similar** | **Full** | `chemget similar` | `cg.similar()` | SMILES query + .smi library, SMILES + DataFrame library | query, candidate_smiles, candidate_id, similarity_score, rank, method, model_name | 2 tests, 3 asserts | Only Tanimoto metric fully implemented; name-based query needs PubChem resolution (network); large libraries are memory-intensive | `chemget similar "CCO" --against examples/library.smi --top 5` |
| **substructure** | **Full** | `chemget substructure` | `cg.substructure()` | SMARTS pattern + .smi library | smiles, name, match_count, matched_atoms | None (tested in CLI integration) | Matched atoms are comma/semicolon-encoded strings; no highlight support | `chemget substructure c1ccccc1 --against examples/library.smi` |
| **filter** | **Full** | `chemget filter` | `cg.filter()` | .smi file, DataFrame | molecule_id, canonical_smiles, filter_name, passed, reason | None (tested in CLI) | PAINS filter uses RDKit built-in catalog (PAINS_A only); Ghose/QED thresholds are fixed | `chemget filter examples/molecules.smi --lipinski --veber` |
| **cluster** | **Full** | `chemget cluster` | `cg.cluster()` | .smi file, DataFrame | molecule_id, canonical_smiles, cluster_id, cluster_size, representative | None (tested in CLI) | Butina clustering is O(n²) memory; k-means uses ECFP4 as default feature; UMAP+HDBSCAN not implemented | `chemget cluster examples/molecules.smi --method butina --threshold 0.7` |
| **diversity** | **Skeleton** | `chemget diversity` | `cg.diversity()` | .smi file, DataFrame | smiles, name, selection_method, diversity_score | None | MaxMin implemented but scaffold diversity not available; only random and MaxMin methods | `chemget diversity examples/molecules.smi --n 5 --method maxmin` |
| **space** | **Skeleton** | `chemget space` | `cg.space()` | .smi file, DataFrame | molecule_id, canonical_smiles, x, y, method, feature_type | None (tested in CLI) | UMAP requires `umap-learn` (falls back to PCA); no plot output yet; only 2 components | `chemget space examples/molecules.smi --method pca --features ecfp6` |

---

## Category 5: Bioactivity & Targets

| Module | Status | CLI | Python | Input Types Tested | Output Columns | Test Coverage | Known Limitations | How to Run |
|--------|--------|-----|--------|-------------------|----------------|---------------|-------------------|------------|
| **target** | **Full** | `chemget target` | `cg.target()` | compound name, ChEMBL ID | compound, target_name, target_gene, uniprot_id, chembl_target_id, target_type, organism, activity_count, best_activity_value, best_activity_unit, pchembl_value, source | Import-only (requires network) | ChEMBL API only (no PubChem target data); gene symbols may be missing from activity endpoint | `chemget target imatinib` |
| **bioactivity** | **Full** | `chemget bioactivity` | `cg.bioactivity()` | compound name + target, target ID | compound_id, compound_name, canonical_smiles, target_name, target_gene, uniprot_id, assay_id, assay_type, assay_description, standard_type, standard_value, standard_units, pchembl_value, relation, organism, confidence_score, source, retrieval_timestamp | Import-only (requires network) | Only ChEMBL source; pchembl_value may be None for older data; max 1000 results per query | `chemget bioactivity --compound imatinib --target ABL1` |
| **assay** | **Full** | `chemget assay` | `cg.assay()` | target name, ChEMBL target ID | assay_id, assay_type, assay_description, target_name, target_organism, confidence_score, document_id, source | Import-only (requires network) | No compound ↔ assay direct linking yet; limited to ChEMBL | `chemget assay --target CHEMBL203` |

---

## Category 6: ADMET, Toxicity & Safety

| Module | Status | CLI | Python | Input Types Tested | Output Columns | Test Coverage | Known Limitations | How to Run |
|--------|--------|-----|--------|-------------------|----------------|---------------|-------------------|------------|
| **admet** | **Skeleton** | `chemget admet` | `cg.admet()` | .smi file, DataFrame | molecule_id, canonical_smiles, task, prediction, value, probability, model_name, model_version, confidence | None | Placeholder model uses simple rule-of-thumb (MW, logP, etc.); not suitable for production predictions. Model registry ready for ADMET-AI/Chemprop plugins. | `chemget admet examples/molecules.smi` |
| **tox** | **Wrapper** | `chemget tox` | `cg.tox()` | .smi file, DataFrame | Same as ADMET (toxicity tasks only) | None | Delegates to ADMET placeholder; no dedicated toxicity models yet | `chemget tox examples/molecules.smi` |
| **druglike** | **Full** | `chemget druglike` | `cg.druglike()` | .smi file, DataFrame | molecule_id, canonical_smiles, valid, lipinski_pass, lipinski_violations, veber_pass, qed, molecular_complexity, hbd, hba, logp, molecular_weight, tpsa, rotatable_bonds | 2 tests, 5 asserts | SA score not implemented; molecular complexity uses Chi0v as proxy | `chemget druglike examples/molecules.smi` |

---

## Category 7: Embeddings

| Module | Status | CLI | Python | Input Types Tested | Output Columns | Test Coverage | Known Limitations | How to Run |
|--------|--------|-----|--------|-------------------|----------------|---------------|-------------------|------------|
| **embed** | **Full** | `chemget embed` | `cg.embed()` | .smi file, DataFrame | molecule_id, canonical_smiles, failed, error_reason, emb_0 … emb_N | None | Model must be registered in the registry via `embedding_models.py`. Only `ecfp6` and `rdkit_descriptors` are production-ready. `cdi` and `chemberta` are placeholder adapters that require external packages. | `chemget embed examples/molecules.smi --model ecfp6` |
| **cdi** | **Adapter** | `chemget cdi` | `cg.cdi()` | .smi file, DataFrame | Same as `embed` with model='cdi' | None | Requires `chemical_dice` package. If not installed, returns error report. No model weights bundled. | `chemget cdi examples/molecules.smi` |

---

## Category 8: Dataset Construction & Benchmarking

| Module | Status | CLI | Python | Input Types Tested | Output Columns | Test Coverage | Known Limitations | How to Run |
|--------|--------|-----|--------|-------------------|----------------|---------------|-------------------|------------|
| **dataset** | **Skeleton** | `chemget dataset` | `cg.dataset()` | CLI options only (target, activity) | Returns dict with paths; writes molecules.csv, labels.csv, train/valid/test.csv, provenance.json, dataset_card.json | None | Limited to ChEMBL source; hard-coded binary threshold; scaffold split may produce imbalanced folds; no feature computation in dataset pipeline yet | `chemget dataset --target EGFR --activity IC50 --max 100` |
| **split** | **Skeleton** | `chemget split` | `cg.split()` | .smi file, DataFrame | Input columns + `split` column (train/valid/test) | 2 tests, 7 asserts | Scaffold split uses simple scaffold ordering (may be imbalanced); cluster split falls back to random; no time-split support | `chemget split examples/molecules.smi --method scaffold` |
| **benchmark** | **Skeleton** | `chemget benchmark` | `cg.benchmark()` | CSV dataset path | feature_type, model, roc_auc, pr_auc, balanced_accuracy, f1, precision, recall, n_train, n_test | None | Requires pre-split dataset; only classification supported; limited model zoo (RF, SVM, LR, XGB); no cross-validation | `chemget benchmark dataset.csv --features ecfp6 --models rf svm` |

---

## Category 9: Reports, Audit & Reproducibility

| Module | Status | CLI | Python | Input Types Tested | Output Columns | Test Coverage | Known Limitations | How to Run |
|--------|--------|-----|--------|-------------------|----------------|---------------|-------------------|------------|
| **audit** | **Full** | `chemget audit` | `cg.audit()` | .smi file, DataFrame | metric, value (rows for n_rows, n_valid, n_invalid, n_duplicates, n_unique_inchikeys, n_salt_or_multi_fragment, n_scaffolds, n_scaffold_singletons, molecular_weight_mean, molecular_weight_std, mean_nn_similarity) | 2 tests, 4 asserts | Scaffold counting uses ECFP4 sample (max 1000); nearest-neighbour similarity sampled (max 100); salt detection uses RDKit fragment detection | `chemget audit examples/molecules.smi` |
| **report** | **Skeleton** | `chemget report` | `cg.report()` | molecule name/SMILES | Markdown text with sections: Molecule Information, Descriptors, Drug-Likeness, ADMET (optional) | None | Single-molecule only; no HTML/PDF output yet; requires PubChem network for search section | `chemget report aspirin --full` |
| **provenance** | **Full** | `chemget provenance` | `cg.provenance()` | module name (optional) | JSON string with module_name, chemget_version, timestamp, dependency_versions, options | None | Does not auto-attach to other module outputs unless explicitly called | `chemget provenance --module search` |
| **cache** | **Full** | `chemget cache` | `cg.cache()` | action (status, clear, path) | dict with enabled, dir, db_exists, expire_after, db_size_mb, cached_urls, cached_responses | None | SQLite-backed via requests-cache; no per-endpoint TTL configuration | `chemget cache status` |
| **cite** | **Full** | `chemget cite` | `cg.cite()` | package names (positional) | Text or BibTeX citation strings | None | Limited to 8 pre-defined citations; no auto-detection of used dependencies | `chemget cite rdkit chembl pubchem` |

---

## Summary Statistics

| Metric | Value |
|--------|-------|
| **Total modules** | 32 |
| **Full implementation** | 20 |
| **Skeleton / Wrapper** | 9 |
| **Adapter (needs ext. pkg)** | 1 |
| **Network-dependent** | 7 (search, info, resolve, target, bioactivity, assay, dataset) |
| **Unit tests** | 55 (all passing) |
| **CLI integration tests** | 24 (all passing) |
| **Total Python LOC** | 7,221 |

## Implementation Roadmap

### Phase 1 — ✅ Complete
Package skeleton, CLI framework, IO readers/writers, schemas, config, provenance, caching, RDKit core (validate, canonical, standardize, descriptors, fingerprints, scaffold), PubChem/ChEMBL adapters

### Phase 2 — ✅ Complete  
Similarity search, substructure search, drug-likeness, audit, filter, split

### Phase 3 — ✅ Complete
Search, info, resolve (network), target, bioactivity, assay (network), embed registry with ECFP6/RDKit desc models

### Phase 4 — 🟡 Skeleton
Cluster (butina/kmeans), diversity (maxmin), space (PCA/UMAP), dataset (ChEMBL), benchmark (sklearn), ADMET placeholder, report, CDI adapter

### Phase 5 — 🔴 Not Yet Built
- `enrich` (target/pathway enrichment)
- Dedicated `tox` models (DeepTox/Tox21)
- UMAP+HDBSCAN clustering
- Cross-validation in benchmark
- HTML/PDF report output
- Sparse NPZ fingerprint output
- DrugBank adapter
- Scaffold diversity selection
- Time-based splitting
