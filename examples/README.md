# chemget Examples

## Quick demos

```bash
# Search
chemget search aspirin
chemget search CHEMBL25 --source chembl

# Molecule info
chemget info aspirin

# Resolve identifiers
chemget resolve aspirin --to smiles inchikey pubchem chembl

# Validate molecules
chemget validate molecules.smi

# Canonicalize
chemget canonical molecules.smi

# Standardize
chemget standardize molecules.smi --remove-salts --largest-fragment

# Descriptors
chemget descriptors molecules.smi --type rdkit

# Fingerprints
chemget fingerprint molecules.smi --type ecfp6

# Scaffolds
chemget scaffold molecules.smi --summary

# Similarity search
chemget similar aspirin --against library.smi --top 5

# Target lookup
chemget target imatinib

# Dataset QC
chemget audit molecules.smi
```

## Python API

```python
import chemget as cg

# Search
df = cg.search("aspirin")
print(df)

# Compute descriptors
df_desc = cg.descriptors("molecules.smi", kind="rdkit")
print(df_desc)

# Similarity search
df_sim = cg.similar("aspirin", against="library.smi", top_k=5)
print(df_sim)

# Embeddings
df_emb = cg.embed("molecules.smi", model="ecfp6")
print(df_emb)
```
