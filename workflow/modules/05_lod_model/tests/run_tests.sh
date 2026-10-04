#!/usr/bin/env bash
set -Eeuo pipefail
PKG_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"

bash -n "$PKG_DIR/run.sh" "$PKG_DIR/scripts/preflight.sh" "$PKG_DIR/scripts/run_lod_resolution.sh"
python3 -m py_compile "$PKG_DIR/scripts/prepare_lod.py"
grep -q 'min_valid_fraction == 0.80' "$PKG_DIR/scripts/fit_lod_resolution.R"
grep -q 'NON_ESTIMABLE_BOOTSTRAP_MONOTONICITY_BELOW_80_PERCENT' "$PKG_DIR/scripts/fit_lod_resolution.R"
grep -q 'NON_ESTIMABLE_EXTRAPOLATED_BELOW_OBSERVED_VAF' "$PKG_DIR/scripts/fit_lod_resolution.R"
grep -q 'NON_ESTIMABLE_EXTRAPOLATED_ABOVE_OBSERVED_VAF' "$PKG_DIR/scripts/fit_lod_resolution.R"
grep -q 'if (reportable) raw_est else NA_real_' "$PKG_DIR/scripts/fit_lod_resolution.R"
grep -q $'^minimum_bootstrap_valid_fraction\t0.80$' "$PKG_DIR/config/scientific_contract.tsv"
grep -q $'^optimizer_change\tNO$' "$PKG_DIR/config/scientific_contract.tsv"
grep -q $'^truth_membership_change\tNO$' "$PKG_DIR/config/scientific_contract.tsv"
if grep -q 'bootstrap validity below 80%' "$PKG_DIR/scripts/fit_lod_resolution.R"; then
    echo "TEST=FAIL old_global_abort_present" >&2
    exit 1
fi
echo "PACKAGE_TESTS=PASS"
