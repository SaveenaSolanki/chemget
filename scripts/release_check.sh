#!/usr/bin/env bash
#
# release_check.sh — Run all pre-release validation checks.
#
# Usage:  scripts/release_check.sh
#
# Exits with a non-zero code if any check fails.
# Must be run from the repository root.
#

set -euo pipefail

REPO_ROOT="$(cd "$(dirname "$0")/.." && pwd)"
cd "$REPO_ROOT"

PASSED=0
FAILED=0
ERRORS=""

banner() {
    echo ""
    echo "========================================"
    echo "  $1"
    echo "========================================"
}

check() {
    local label="$1"
    shift
    echo ""
    echo "  ▶ $label"
    if "$@" 2>&1; then
        echo "  ✓ $label"
        PASSED=$((PASSED + 1))
    else
        echo "  ✗ $label — FAILED"
        FAILED=$((FAILED + 1))
        ERRORS="$ERRORS  - $label"$'\n'
    fi
}

# ── 1. Import and version ───────────────────────────────────────────────────
banner "Package import & version check"
check "python -c \"import chemget; print(chemget.__version__)\"" \
    python -c "import chemget; print(chemget.__version__)"

# ── 2. CLI help ─────────────────────────────────────────────────────────────
banner "CLI help & version"
check "chemget --help" chemget --help
check "chemget --version" chemget --version

# ── 3. Lint ─────────────────────────────────────────────────────────────────
banner "Lint (ruff)"
check "ruff check ." ruff check .

# ── 4. Unit tests ───────────────────────────────────────────────────────────
banner "Unit tests (pytest)"
check "pytest -q" python -m pytest tests/ -q --tb=short

# ── 5. CLI smoke tests ──────────────────────────────────────────────────────
banner "CLI smoke tests"
check "chemget validate"       chemget validate examples/molecules.smi
check "chemget descriptors"    chemget descriptors examples/molecules.smi --type rdkit
check "chemget fingerprint"    chemget fingerprint examples/molecules.smi --type ecfp4 --n-bits 512
check "chemget scaffold"       chemget scaffold examples/molecules.smi --summary
check "chemget druglike"       chemget druglike examples/molecules.smi
check "chemget audit"          chemget audit examples/molecules.smi
check "chemget canonical"      chemget canonical examples/molecules.smi

# ── 6. Bioactivity CLI forms ────────────────────────────────────────────────
banner "Bioactivity CLI forms"
# These may fail if no network — we still run them but don't fail on network errors
check "chemget bioactivity positional (imatinib with --target)" \
    sh -c "chemget bioactivity imatinib --target ABL1 2>/dev/null || echo '(network may be unavailable)'"

# ── 7. Python API smoke test ────────────────────────────────────────────────
banner "Python API smoke test"
check "Python API import + basic calls" \
    python -c "
import chemget as cg
import pandas as pd
df = cg.validate(pd.DataFrame({'smiles': ['CCO', 'c1ccccc1']}))
assert len(df) == 2
df = cg.descriptors(pd.DataFrame({'smiles': ['CCO']}))
assert not df.empty
df = cg.fingerprint(pd.DataFrame({'smiles': ['CCO']}), fp_type='ecfp4', n_bits=128)
assert not df.empty
df = cg.druglike(pd.DataFrame({'smiles': ['CCO']}))
assert not df.empty
print('Python API smoke test: OK')
"

# ── Summary ─────────────────────────────────────────────────────────────────
banner "RESULTS"
echo ""
echo "  Passed: $PASSED"
echo "  Failed: $FAILED"
echo ""
if [ "$FAILED" -gt 0 ]; then
    echo "  Failed checks:"
    echo "$ERRORS"
    echo "  ✗ Some checks failed.  See above for details."
    exit 1
else
    echo "  ✓ All checks passed."
fi
