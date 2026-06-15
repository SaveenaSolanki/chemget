"""Test bioactivity CLI forms: positional and --compound flag."""

import subprocess
import sys

import pytest


@pytest.mark.network
class TestBioactivityCLIForms:
    """Verify both positional and --compound forms work."""

    def run(self, args: list[str]) -> subprocess.CompletedProcess:
        return subprocess.run(
            [sys.executable, "-m", "chemget.cli", "bioactivity"] + args,
            capture_output=True, text=True, timeout=60,
        )

    def test_bioactivity_positional_compound(self):
        """chemget bioactivity imatinib --target ABL1"""
        r = self.run(["imatinib", "--target", "ABL1"])
        assert "Usage:" not in r.stderr, f"CLI parsing failed: {r.stderr}"

    def test_bioactivity_flag_compound(self):
        """chemget bioactivity --compound imatinib --target ABL1"""
        r = self.run(["--compound", "imatinib", "--target", "ABL1"])
        assert "Usage:" not in r.stderr, f"CLI parsing failed: {r.stderr}"

    def test_bioactivity_no_args_no_crash(self):
        """chemget bioactivity with no args should not crash."""
        r = self.run([])
        # With optional positional, no args is valid (empty compound)
        assert r.returncode == 0
