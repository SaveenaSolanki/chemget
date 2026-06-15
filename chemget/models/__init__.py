"""Model infrastructure for chemget."""

import chemget.models.admet_models  # noqa: F401

# Import model implementations to register them
import chemget.models.embedding_models  # noqa: F401
from chemget.models.registry import (
    ModelAdapter,
    ModelRegistry,
    get_adapter,
    list_models,
    register_adapter,
)

__all__ = [
    "ModelRegistry",
    "ModelAdapter",
    "register_adapter",
    "get_adapter",
    "list_models",
]
