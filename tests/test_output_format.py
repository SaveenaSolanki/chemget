"""Test output format handling across modules."""

import tempfile
from pathlib import Path

import pandas as pd

from chemget.io.writers import SUPPORTED_FORMATS, _format_table, write_output


class TestFormatTable:
    """Test the rich-table output formatter."""

    def test_table_basic(self):
        df = pd.DataFrame({"name": ["ethanol", "benzene"], "smiles": ["CCO", "c1ccccc1"]})
        table_str = _format_table(df)
        assert "ethanol" in table_str
        assert "benzene" in table_str
        assert "CCO" in table_str

    def test_table_truncation(self):
        """Long values should be truncated."""
        df = pd.DataFrame({"name": ["a" * 100], "smiles": ["CCO"]})
        table_str = _format_table(df, max_col_width=20)
        assert "..." in table_str  # truncated
        # Full value not in table (but is in original df)
        assert "a" * 100 not in table_str

    def test_table_max_rows(self):
        """More than max_rows should truncate with '...' indicator."""
        df = pd.DataFrame({"x": range(100)})
        table_str = _format_table(df, max_rows=5)
        # The rich table shows '...' for overflow rows
        assert "..." in table_str

    def test_table_empty(self):
        df = pd.DataFrame()
        table_str = _format_table(df)
        assert table_str is not None


class TestWriteOutput:
    """Test the centralized write_output function."""

    def test_write_csv(self):
        df = pd.DataFrame({"smiles": ["CCO"]})
        with tempfile.NamedTemporaryFile(suffix=".csv", delete=False) as f:
            p = f.name
        try:
            write_output(df, p, fmt="csv")
            result = pd.read_csv(p)
            assert len(result) == 1
        finally:
            Path(p).unlink()

    def test_write_parquet(self):
        df = pd.DataFrame({"smiles": ["CCO"]})
        with tempfile.NamedTemporaryFile(suffix=".parquet", delete=False) as f:
            p = f.name
        try:
            write_output(df, p, fmt="parquet")
            result = pd.read_parquet(p)
            assert len(result) == 1
        finally:
            Path(p).unlink()

    def test_write_json(self):
        df = pd.DataFrame({"smiles": ["CCO"]})
        with tempfile.NamedTemporaryFile(suffix=".json", delete=False) as f:
            p = f.name
        try:
            write_output(df, p, fmt="json")
            result = pd.read_json(p)
            assert len(result) == 1
        finally:
            Path(p).unlink()

    def test_write_tsv(self):
        df = pd.DataFrame({"smiles": ["CCO"]})
        with tempfile.NamedTemporaryFile(suffix=".tsv", delete=False) as f:
            p = f.name
        try:
            write_output(df, p, fmt="tsv")
            result = pd.read_csv(p, sep="\t")
            assert len(result) == 1
        finally:
            Path(p).unlink()

    def test_write_table_no_path(self):
        """Table format with no path should return a string."""
        df = pd.DataFrame({"smiles": ["CCO"]})
        result = write_output(df, fmt="table")
        assert isinstance(result, str)
        assert "CCO" in result

    def test_unknown_format_fallback(self):
        """Unknown format should fall back to CSV without error."""
        df = pd.DataFrame({"smiles": ["CCO"]})
        with tempfile.NamedTemporaryFile(suffix=".csv", delete=False) as f:
            p = f.name
        try:
            write_output(df, p, fmt="unknown_format")
            assert Path(p).exists()
        finally:
            Path(p).unlink()

    def test_supported_formats(self):
        assert "table" in SUPPORTED_FORMATS
        assert "csv" in SUPPORTED_FORMATS
        assert "parquet" in SUPPORTED_FORMATS
