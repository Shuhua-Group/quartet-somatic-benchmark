#!/usr/bin/env bash
set -Eeuo pipefail
PKG_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
source "$PKG_DIR/config/project.env"
OUT="$OUT_BASE/$STAMP"
[[ ! -e "$OUT" ]] || { echo "ERROR output exists: $OUT" >&2; exit 91; }
mkdir -p "$OUT/00_contract" "$OUT/01_glmm_numerical_audit" "$OUT/02_exact_unit" "$OUT/03_release_gate"

bash "$PKG_DIR/scripts/preflight.sh"
cp "$PKG_DIR/config/project.env" "$OUT/00_contract/project.env"
cp "$PKG_DIR/config/scientific_contract.tsv" "$OUT/00_contract/scientific_contract.tsv"
cp "$PKG_DIR/config/expected_exact_unit.tsv" "$OUT/00_contract/expected_exact_unit.tsv"
sha256sum "$GLMM_B_INPUT" "$GLMM_B_CHECKSUM" "$GLMM_B_COMPLETED" \
    "$GLMM_B_MODELS/model_gate_summary.tsv" "$GLMM_B_MODELS/STATUS.tsv" \
    > "$OUT/00_contract/frozen_inputs.sha256"

"$MATCHED_R_ENV/bin/Rscript" "$PKG_DIR/scripts/audit_glmm_b.R" \
    "$GLMM_B_MODELS" "$OUT/01_glmm_numerical_audit"
python3 "$PKG_DIR/scripts/exact_unit_analysis.py" \
    --input "$GLMM_B_INPUT" --output "$OUT/02_exact_unit" --bootstraps "$UNIT_BOOTSTRAPS"
python3 "$PKG_DIR/scripts/validate_results.py" \
    --observed "$OUT/02_exact_unit/exact_unit_tests.tsv" \
    --expected "$PKG_DIR/config/expected_exact_unit.tsv"

grep -q $'^inferentially_valid_fits\t0$' "$OUT/01_glmm_numerical_audit/GLMM_B_STATUS.tsv"
grep -q $'^incomplete_pairs\t0$' "$OUT/02_exact_unit/analysis_contract.tsv"
{
    echo $'status\tGLMM_B_RESOLUTION_COMPLETE'
    echo $'glmm_b_inferentially_valid_fits\t0/6'
    echo $'glmm_b_coefficient_interpretation\tPROHIBITED'
    echo $'exact_unit_prespecified_strata\t4'
    echo $'exact_unit_inference_scope\tTECHNICAL_MOLECULAR_UNIT_ROBUSTNESS'
    echo $'biological_population_inference\tPROHIBITED'
    echo $'additional_optimizer_search\tNO'
} > "$OUT/03_release_gate/STATUS.tsv"

sha256sum \
    "$OUT/00_contract/project.env" "$OUT/00_contract/scientific_contract.tsv" "$OUT/00_contract/expected_exact_unit.tsv" "$OUT/00_contract/frozen_inputs.sha256" \
    "$OUT/01_glmm_numerical_audit/corrected_model_gate_summary.tsv" \
    "$OUT/01_glmm_numerical_audit/GLMM_B_STATUS.tsv" "$OUT/01_glmm_numerical_audit/sessionInfo.txt" \
    "$OUT/02_exact_unit/unit_paired_vaf.tsv" "$OUT/02_exact_unit/exact_unit_tests.tsv" \
    "$OUT/02_exact_unit/stratum_input_qc.tsv" "$OUT/02_exact_unit/analysis_contract.tsv" \
    "$OUT/02_exact_unit/manuscript_results.txt" "$OUT/02_exact_unit/input_identity.tsv" \
    "$OUT/03_release_gate/STATUS.tsv" > "$OUT/03_release_gate/outputs.sha256"
date -Is > "$OUT/03_release_gate/completed.txt"
printf '%s\n' "$OUT" > "$OUT_BASE/latest_output.txt"
echo "GLMM_B_RESOLUTION_RELEASE=PASS output=$OUT"
