# chemget

**A gget-inspired CLI and Python toolkit for cheminformatics.**

`chemget` lets you search molecules, compute descriptors, generate fingerprints, retrieve bioactivity data, build ML-ready datasets, and more — all from simple one-line commands.

```bash
chemget search aspirin
chemget info aspirin
chemget standardize molecules.smi
chemget fingerprint molecules.smi --type ecfp6
chemget similar aspirin --against library.smi --top 10
chemget bioactivity imatinib --target ABL1
chemget embed molecules.smi --model cdi
```

## Installation

### Requirements

- **Python 3.10+**
- **RDKit** (required for all core cheminformatics modules)

### From PyPI

```bash
pip install chemget

# With optional dependencies:
pip install chemget[full]
```

### From conda-forge (recommended for RDKit on some platforms)

```bash
conda create -n chemget python=3.12
conda activate chemget
conda install -c conda-forge rdkit
pip install chemget
```

> **Note:** RDKit is a core dependency of chemget.  It is used in every module that
> processes molecules (validation, descriptors, fingerprints, scaffolds, similarity,
> substructure, clustering, chemical space, embeddings, drug-likeness, filters, and
> more).  `pip install rdkit` works on most platforms.  If you encounter issues,
> the conda-forge channel is the most reliable installation path for RDKit.

### Verify installation

```bash
chemget --version
chemget --help
```

## Troubleshooting

### `ModuleNotFoundError: No module named 'rdkit'`

RDKit is required for all core cheminformatics modules.  Install it:

- **pip (most platforms):** `pip install rdkit`
- **conda-forge (recommended for Windows / older Linux):** `conda install -c conda-forge rdkit`

After installing, restart your Python session and try again.

## Quick Start

```python
import chemget as cg

# Search for a molecule
df = cg.search("aspirin")
print(df)

# Compute descriptors
df_desc = cg.descriptors("molecules.smi", kind="rdkit")
print(df_desc)

# Find similar molecules
df_sim = cg.similar("aspirin", against="library.smi", top_k=10)
print(df_sim)
```

## Module Reference

| Module | CLI | Python | Description |
|--------|-----|--------|-------------|
| `search` | `chemget search` | `cg.search()` | Search molecules by name, SMILES, or ID |
| `info` | `chemget info` | `cg.info()` | Molecule metadata |
| `resolve` | `chemget resolve` | `cg.resolve()` | Cross-reference identifiers |
| `validate` | `chemget validate` | `cg.validate()` | Validate molecular structures |
| `canonical` | `chemget canonical` | `cg.canonical()` | Canonicalize SMILES |
| `standardize` | `chemget standardize` | `cg.standardize()` | Standardize molecules |
| `convert` | `chemget convert` | `cg.convert()` | Convert file formats |
| `descriptors` | `chemget descriptors` | `cg.descriptors()` | Compute molecular descriptors |
| `fingerprint` | `chemget fingerprint` | `cg.fingerprint()` | Generate fingerprints |
| `scaffold` | `chemget scaffold` | `cg.scaffold()` | Extract Bemis-Murcko scaffolds |
| `similar` | `chemget similar` | `cg.similar()` | Similarity search |
| `substructure` | `chemget substructure` | `cg.substructure()` | Substructure search |
| `cluster` | `chemget cluster` | `cg.cluster()` | Cluster molecules |
| `diversity` | `chemget diversity` | `cg.diversity()` | Diverse subset selection |
| `space` | `chemget space` | `cg.space()` | Chemical space projection |
| `filter` | `chemget filter` | `cg.filter()` | Medicinal chemistry filters |
| `target` | `chemget target` | `cg.target()` | Retrieve known targets |
| `bioactivity` | `chemget bioactivity` | `cg.bioactivity()` | Bioactivity data retrieval |
| `assay` | `chemget assay` | `cg.assay()` | Assay metadata |
| `admet` | `chemget admet` | `cg.admet()` | ADMET predictions |
| `tox` | `chemget tox` | `cg.tox()` | Toxicity predictions |
| `druglike` | `chemget druglike` | `cg.druglike()` | Drug-likeness profiling |
| `embed` | `chemget embed` | `cg.embed()` | Molecular embeddings |
| `cdi` | `chemget cdi` | `cg.cdi()` | ChemicalDice embeddings |
| `dataset` | `chemget dataset` | `cg.dataset()` | ML-ready dataset construction |
| `split` | `chemget split` | `cg.split()` | Train/validation/test splits |
| `benchmark` | `chemget benchmark` | `cg.benchmark()` | Benchmark representations |
| `audit` | `chemget audit` | `cg.audit()` | Dataset quality control |
| `report` | `chemget report` | `cg.report()` | Molecule reports |
| `provenance` | `chemget provenance` | `cg.provenance()` | Track output provenance |
| `cache` | `chemget cache` | `cg.cache()` | Manage API cache |
| `cite` | `chemget cite` | `cg.cite()` | Generate citations |

## Output Formats

All modules support multiple output formats:
- Terminal table (default)
- CSV (`.csv`)
- TSV (`.tsv`)
- JSON (`.json`)
- Parquet (`.parquet`)
- SDF (`.sdf`)
- NPZ (`.npz`)

## Design Philosophy

`chemget` follows the `gget` philosophy:

- Each module answers one clear molecular question.
- Modules can be used independently.
- Outputs from one module feed into another.
- All results include provenance metadata.
- Always report failures; never silently drop molecules.
- Reproducible by design with deterministic seeds and full provenance tracking.

## License

MIT
