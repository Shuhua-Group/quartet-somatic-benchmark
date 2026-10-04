#!/usr/bin/env bash
set -Eeuo pipefail
PKG_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
bash -n "$PKG_DIR/run.sh" "$PKG_DIR/scripts/preflight.sh" "$PKG_DIR/scripts/run_all.sh"
python3 -m py_compile "$PKG_DIR/scripts/exact_unit_analysis.py" "$PKG_DIR/scripts/validate_results.py" "$PKG_DIR/tests/test_functions.py"
python3 "$PKG_DIR/tests/test_functions.py"
grep -q $'^glmm_refit\tNO$' "$PKG_DIR/config/scientific_contract.tsv"
grep -q $'^optimizer_search\tNO$' "$PKG_DIR/config/scientific_contract.tsv"
grep -q $'^inference_scope\tTECHNICAL_MOLECULAR_UNIT_ROBUSTNESS_NOT_BIOLOGICAL_POPULATION_INFERENCE$' "$PKG_DIR/config/scientific_contract.tsv"
grep -q 'finite_positive_se' "$PKG_DIR/scripts/audit_glmm_b.R"
grep -q 'valid_discrete_loglik' "$PKG_DIR/scripts/audit_glmm_b.R"
echo "PACKAGE_TESTS=PASS"
