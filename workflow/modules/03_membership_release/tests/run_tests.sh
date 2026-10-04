#!/usr/bin/env bash
set -Eeuo pipefail
PKG_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
bash -n "$PKG_DIR/run.sh" "$PKG_DIR/scripts/run_integration.sh"
python3 -m py_compile "$PKG_DIR/scripts/build_registry.py" "$PKG_DIR/scripts/write_vcf.py" "$PKG_DIR/tests/test_membership.py"
python3 "$PKG_DIR/tests/test_membership.py" "${CROSSWALK:-/nonexistent/public-fixture.tsv}"
grep -F $'artifact_policy\t1_CONFIRMED_ARTIFACT_EXCLUDED_FROM_POSITIVE_VCF_BUT_NOT_AUTOMATICALLY_SUBTRACTED_FROM_BENCHMARK_BED' "$PKG_DIR/config/scientific_contract.tsv" >/dev/null
grep -F $'copy_state_policy\tANNOTATION_ONLY_NOT_A_POSITIVE_MEMBERSHIP_GATE' "$PKG_DIR/config/scientific_contract.tsv" >/dev/null
[[ "$(grep -c 'bedtools sort -faidx "\$FAI" -i -' "$PKG_DIR/scripts/run_integration.sh")" -eq 3 ]]
! grep -q 'bedtools sort -i -' "$PKG_DIR/scripts/run_integration.sh"
echo "TEST_FAI_ORDERED_BENCHMARK_BEDS=PASS"
grep -q '^chr22:22888498:T:A' "$PKG_DIR/config/family_state_corrections.tsv"
grep -q '^chrX:122840926:G:T' "$PKG_DIR/config/family_state_corrections.tsv"
echo "TEST_EXPLICIT_FAMILY_CORRECTIONS=PASS"
echo "PACKAGE_TESTS=PASS"
