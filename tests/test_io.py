"""Test input/output readers and writers."""

import tempfile
from pathlib import Path

import pandas as pd

from chemget.io.readers import (
    iter_smiles_from_input,
    molecule_count,
    read_csv,
    read_file,
    read_smiles,
)
from chemget.io.validators import guess_format
from chemget.io.writers import write_csv, write_parquet


class TestReaders:
    def test_read_smiles(self):
        with tempfile.NamedTemporaryFile(mode="w", suffix=".smi", delete=False) as f:
            f.write("CCO ethanol\n")
            f.write("c1ccccc1 benzene\n")
            p = f.name
        try:
            df = read_smiles(p)
            assert len(df) == 2
            assert list(df.columns) == ["smiles", "name"]
            assert df.iloc[0]["smiles"] == "CCO"
        finally:
            Path(p).unlink()

    def test_read_smiles_no_names(self):
        with tempfile.NamedTemporaryFile(mode="w", suffix=".smi", delete=False) as f:
            f.write("CCO\n")
            f.write("c1ccccc1\n")
            p = f.name
        try:
            df = read_smiles(p)
            assert len(df) == 2
            assert all(df["name"] == "")
        finally:
            Path(p).unlink()

    def test_read_csv(self):
        df = pd.DataFrame({"smiles": ["CCO", "c1ccccc1"], "value": [1, 2]})
        with tempfile.NamedTemporaryFile(mode="w", suffix=".csv", delete=False) as f:
            df.to_csv(f.name, index=False)
            p = f.name
        try:
            result = read_csv(p)
            assert len(result) == 2
        finally:
            Path(p).unlink()

    def test_read_file_auto(self):
        with tempfile.NamedTemporaryFile(mode="w", suffix=".smi", delete=False) as f:
            f.write("CCO\n")
            p = f.name
        try:
            df = read_file(p)
            assert len(df) == 1
        finally:
            Path(p).unlink()

    def test_iter_smiles(self):
        with tempfile.NamedTemporaryFile(mode="w", suffix=".smi", delete=False) as f:
            f.write("CCO ethanol\n")
            p = f.name
        try:
            pairs = list(iter_smiles_from_input(p))
            assert len(pairs) == 1
            assert pairs[0][0] == "CCO"
        finally:
            Path(p).unlink()

    def test_iter_smiles_from_list(self):
        pairs = list(iter_smiles_from_input(["CCO", "c1ccccc1"]))
        assert len(pairs) == 2

    def test_molecule_count(self):
        with tempfile.NamedTemporaryFile(mode="w", suffix=".smi", delete=False) as f:
            f.write("CCO\nc1ccccc1\nCCN\n")
            p = f.name
        try:
            count = molecule_count(p)
            assert count == 3
        finally:
            Path(p).unlink()


class TestWriters:
    def test_write_csv(self):
        df = pd.DataFrame({"smiles": ["CCO"], "name": ["ethanol"]})
        with tempfile.NamedTemporaryFile(mode="w", suffix=".csv", delete=False) as f:
            p = f.name
        try:
            write_csv(df, p)
            result = pd.read_csv(p)
            assert len(result) == 1
        finally:
            Path(p).unlink()

    def test_write_parquet(self):
        df = pd.DataFrame({"smiles": ["CCO"]})
        with tempfile.NamedTemporaryFile(suffix=".parquet", delete=False) as f:
            p = f.name
        try:
            write_parquet(df, p)
            result = pd.read_parquet(p)
            assert len(result) == 1
        finally:
            Path(p).unlink()


class TestFormatGuess:
    def test_guess_csv(self):
        assert guess_format("output.csv") == "csv"

    def test_guess_parquet(self):
        assert guess_format("output.parquet") == "parquet"

    def test_guess_none(self):
        assert guess_format(None) == "table"
