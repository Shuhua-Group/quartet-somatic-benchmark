#!/usr/bin/env bash
set -Eeuo pipefail
PKG_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
source "$PKG_DIR/config/project.env"

OUT="$OUT_BASE/$STAMP"
if [[ -e "$OUT" ]]; then
    echo "ERROR output already exists: $OUT" >&2
    exit 91
fi
mkdir -p "$OUT/00_contract" "$OUT/01_prepared" "$OUT/02_model" "$OUT/03_release_gate"

bash "$PKG_DIR/scripts/preflight.sh"
cp "$PKG_DIR/config/project.env" "$OUT/00_contract/project.env"
cp "$PKG_DIR/config/scientific_contract.tsv" "$OUT/00_contract/scientific_contract.tsv"
sha256sum "$FINAL_STATUS" "$FINAL_REGISTRY" "$PRIMARY_SCORING_IDS" "$LOD_MATRIX" "$TARGET_VAF_MODEL" \
    > "$OUT/00_contract/frozen_inputs.sha256"

python3 "$PKG_DIR/scripts/prepare_lod.py" \
    --ids "$PRIMARY_SCORING_IDS" \
    --registry "$FINAL_REGISTRY" \
    --matrix "$LOD_MATRIX" \
    --target-model "$TARGET_VAF_MODEL" \
    --output "$OUT/01_prepared"

"$MATCHED_R_ENV/bin/Rscript" "$PKG_DIR/scripts/fit_lod_resolution.R" \
    "$OUT/01_prepared/formal_lod_primary_1192.tsv.gz" \
    "$OUT/02_model" "$LOD_BOOTSTRAPS" "$NCORES" "$MIN_BOOTSTRAP_VALID_FRACTION"

grep -q $'^status\tFORMAL_LOD_ANALYSIS_COMPLETE_WITH_NONESTIMABLE_TARGETS$' "$OUT/02_model/STATUS.tsv"
sha256sum \
    "$OUT/00_contract/project.env" "$OUT/00_contract/scientific_contract.tsv" "$OUT/00_contract/frozen_inputs.sha256" \
    "$OUT/01_prepared/formal_lod_primary_1192.tsv.gz" \
    "$OUT/01_prepared/canonical_vaf_estimand.tsv" \
    "$OUT/01_prepared/preparation_contract.tsv" \
    "$OUT/02_model/detection_by_seed.tsv" \
    "$OUT/02_model/LOD50_90_95.tsv" \
    "$OUT/02_model/nonestimable_targets.tsv" \
    "$OUT/02_model/model_coefficients.tsv" \
    "$OUT/02_model/STATUS.tsv" "$OUT/02_model/sessionInfo.txt" \
    > "$OUT/03_release_gate/outputs.sha256"
date -Is > "$OUT/03_release_gate/completed.txt"
printf '%s\n' "$OUT" > "$OUT_BASE/latest_output.txt"
echo "FORMAL_LOD_RELEASE=PASS_WITH_NONESTIMABLE_TARGETS output=$OUT"
