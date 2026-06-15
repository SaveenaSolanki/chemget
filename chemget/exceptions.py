"""Custom exceptions for chemget."""


class ChemGetError(Exception):
    """Base exception for all chemget errors."""


class MoleculeError(ChemGetError):
    """Raised when a molecule operation fails."""


class InvalidSmilesError(MoleculeError):
    """Raised when a SMILES string is invalid."""


class MoleculeNotFoundError(ChemGetError):
    """Raised when a molecule cannot be found in a database."""


class DatabaseError(ChemGetError):
    """Raised when a database API call fails."""


class DatabaseTimeoutError(DatabaseError):
    """Raised when a database API call times out."""


class DatabaseRateLimitError(DatabaseError):
    """Raised when a rate limit is hit."""


class CacheError(ChemGetError):
    """Raised when a cache operation fails."""


class FileFormatError(ChemGetError):
    """Raised when a file format is unsupported or malformed."""


class ConfigurationError(ChemGetError):
    """Raised when configuration is invalid."""


class ModelError(ChemGetError):
    """Raised when a model operation fails."""


class ModelNotInstalledError(ModelError):
    """Raised when an optional model package is not installed."""


class ProvenanceError(ChemGetError):
    """Raised when provenance tracking fails."""


class SchemaValidationError(ChemGetError):
    """Raised when output schema validation fails."""


class IOError(ChemGetError):
    """Raised for input/output errors."""
