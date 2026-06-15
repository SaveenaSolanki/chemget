from __future__ import annotations

"""Module implementations for chemget.

Each module exposes a pure Python function and, where appropriate,
import-time registration with the CLI app via ``register_commands``.
"""

import typer  # noqa: E402

from chemget.modules.admet import admet as admet
from chemget.modules.assay import assay as assay
from chemget.modules.audit import audit as audit
from chemget.modules.benchmark import benchmark as benchmark
from chemget.modules.bioactivity import bioactivity as bioactivity
from chemget.modules.cache import cache as cache
from chemget.modules.canonical import canonical as canonical
from chemget.modules.cdi import cdi as cdi
from chemget.modules.cite import cite as cite
from chemget.modules.cluster import cluster as cluster
from chemget.modules.convert import convert as convert
from chemget.modules.dataset import dataset as dataset
from chemget.modules.descriptors import descriptors as descriptors
from chemget.modules.diversity import diversity as diversity
from chemget.modules.druglike import druglike as druglike
from chemget.modules.embeddings import embed as embed
from chemget.modules.filter import filter_molecules as filter  # noqa: F401
from chemget.modules.fingerprints import fingerprint as fingerprint
from chemget.modules.info import info as info
from chemget.modules.provenance import provenance as provenance
from chemget.modules.report import report as report
from chemget.modules.resolve import resolve as resolve
from chemget.modules.scaffold import scaffold as scaffold
from chemget.modules.search import search as search
from chemget.modules.similarity import similar as similar
from chemget.modules.space import space as space
from chemget.modules.split import split as split
from chemget.modules.standardize import standardize as standardize
from chemget.modules.substructure import substructure as substructure
from chemget.modules.target import target as target
from chemget.modules.tox import tox as tox
from chemget.modules.validate import validate as validate


def register_commands(app: typer.Typer) -> None:
    """Register all module CLI commands with a typer app."""
    from chemget.modules.admet import register as _reg_admet
    from chemget.modules.assay import register as _reg_assay
    from chemget.modules.audit import register as _reg_audit
    from chemget.modules.benchmark import register as _reg_benchmark
    from chemget.modules.bioactivity import register as _reg_bioactivity
    from chemget.modules.cache import register as _reg_cache
    from chemget.modules.canonical import register as _reg_canonical
    from chemget.modules.cdi import register as _reg_cdi
    from chemget.modules.cite import register as _reg_cite
    from chemget.modules.cluster import register as _reg_cluster
    from chemget.modules.convert import register as _reg_convert
    from chemget.modules.dataset import register as _reg_dataset
    from chemget.modules.descriptors import register as _reg_descriptors
    from chemget.modules.diversity import register as _reg_diversity
    from chemget.modules.druglike import register as _reg_druglike
    from chemget.modules.embeddings import register as _reg_embed
    from chemget.modules.filter import register as _reg_filter
    from chemget.modules.fingerprints import register as _reg_fingerprint
    from chemget.modules.info import register as _reg_info
    from chemget.modules.provenance import register as _reg_provenance
    from chemget.modules.report import register as _reg_report
    from chemget.modules.resolve import register as _reg_resolve
    from chemget.modules.scaffold import register as _reg_scaffold
    from chemget.modules.search import register as _reg_search
    from chemget.modules.similarity import register as _reg_similar
    from chemget.modules.space import register as _reg_space
    from chemget.modules.split import register as _reg_split
    from chemget.modules.standardize import register as _reg_standardize
    from chemget.modules.substructure import register as _reg_substructure
    from chemget.modules.target import register as _reg_target
    from chemget.modules.tox import register as _reg_tox
    from chemget.modules.validate import register as _reg_validate

    _reg_search(app)
    _reg_info(app)
    _reg_resolve(app)
    _reg_validate(app)
    _reg_canonical(app)
    _reg_standardize(app)
    _reg_convert(app)
    _reg_descriptors(app)  # correct name in registration
    _reg_fingerprint(app)
    _reg_scaffold(app)
    _reg_similar(app)
    _reg_substructure(app)
    _reg_cluster(app)
    _reg_diversity(app)
    _reg_space(app)
    _reg_filter(app)
    _reg_target(app)
    _reg_bioactivity(app)
    _reg_assay(app)
    _reg_admet(app)
    _reg_tox(app)
    _reg_druglike(app)
    _reg_embed(app)
    _reg_cdi(app)
    _reg_dataset(app)
    _reg_split(app)
    _reg_benchmark(app)
    _reg_audit(app)
    _reg_report(app)
    _reg_provenance(app)
    _reg_cache(app)
    _reg_cite(app)
