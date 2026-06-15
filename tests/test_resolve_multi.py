"""Test resolve multi-value option parsing and CLI forms."""

import subprocess
import sys

import pandas as pd

from chemget.modules.resolve import resolve


class TestResolvePythonAPI:
    """Test resolve() with various ``to`` list forms."""

    def test_resolve_default_to(self):
        """Default resolves to smiles, inchikey, pubchem_cid, chembl_id."""
        df = resolve("aspirin", source="pubchem")
        assert not df.empty
        # Default columns
        expected = {"canonical_smiles", "inchikey", "pubchem_cid", "chembl_id"}
        assert expected.issubset(set(df.columns))

    def test_resolve_single_target(self):
        df = resolve("aspirin", to=["inchikey"], source="pubchem")
        assert not df.empty
        assert list(df.columns) == ["inchikey"]

    def test_resolve_multiple_targets_list(self):
        df = resolve("aspirin", to=["smiles", "inchikey", "pubchem"], source="pubchem")
        assert not df.empty
        assert "canonical_smiles" in df.columns or "smiles" in df.columns
        assert "inchikey" in df.columns

    def test_resolve_unknown_target(self):
        df = resolve("aspirin", to=["smiles", "unknown_id"], source="pubchem")
        assert not df.empty

    def test_resolve_with_dataframe_input(self):
        df_in = pd.DataFrame({"query": ["aspirin", "caffeine"]})
        df = resolve(df_in, to=["smiles", "inchikey"], source="pubchem")
        assert not df.empty
        assert len(df) == 2


class TestResolveCLI:
    """Test CLI resolve with different ``--to`` argument forms."""

    def run(self, args):
        result = subprocess.run(
            [sys.executable, "-m", "chemget.cli"] + args,
            capture_output=True, text=True, timeout=30,
        )
        return result

    def test_resolve_cli_default(self):
        """chemget resolve aspirin"""
        r = self.run(["resolve", "aspirin"])
        assert r.returncode == 0
        assert "BSYNRYMUTXBXSQ" in r.stdout  # InChIKey of aspirin

    def test_resolve_cli_multi_flag(self):
        """chemget resolve aspirin --to smiles --to inchikey --to pubchem"""
        r = self.run(["resolve", "aspirin",
                       "--to", "smiles", "--to", "inchikey", "--to", "pubchem"])
        assert r.returncode == 0, f"stderr: {r.stderr}"
        assert "BSYNRYMUTXBXSQ" in r.stdout

    def test_resolve_cli_space_separated(self):
        """chemget resolve aspirin --to 'smiles inchikey pubchem'"""
        r = self.run(["resolve", "aspirin",
                       "--to", "smiles inchikey pubchem"])
        assert r.returncode == 0, f"stderr: {r.stderr}"
        assert "BSYNRYMUTXBXSQ" in r.stdout

    def test_resolve_cli_single_to(self):
        """chemget resolve aspirin --to inchikey"""
        r = self.run(["resolve", "aspirin", "--to", "inchikey"])
        assert r.returncode == 0
        assert "BSYNRYMUTXBXSQ" in r.stdout


class TestResolveOutputFormat:
    """Test resolve with different output formats."""

    def run(self, args):
        result = subprocess.run(
            [sys.executable, "-m", "chemget.cli"] + args,
            capture_output=True, text=True, timeout=30,
        )
        return result

    def test_resolve_table_format(self):
        """--format table should produce a readable table."""
        r = self.run(["resolve", "aspirin", "--format", "table"])
        assert r.returncode == 0
        assert "BSYNRYMUTXBXSQ" in r.stdout
