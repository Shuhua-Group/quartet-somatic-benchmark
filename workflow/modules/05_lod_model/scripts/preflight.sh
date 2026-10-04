#!/usr/bin/env bash
set -Eeuo pipefail
PKG_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
source "$PKG_DIR/config/project.env"
fail(){ echo "PREFLIGHT=FAIL reason=$*" >&2; exit 90; }
need(){ [[ -s "$1" ]] || fail "missing_or_empty=$1"; }

for cmd in bash awk gzip sha256sum python3; do
    command -v "$cmd" >/dev/null 2>&1 || fail "missing_command=$cmd"
done
for file in "$FINAL_STATUS" "$FINAL_REGISTRY" "$PRIMARY_SCORING_IDS" "$LOD_MATRIX" "$TARGET_VAF_MODEL"; do
    need "$file"
done
[[ -x "$MATCHED_R_ENV/bin/Rscript" ]] || fail "matched_R_missing=$MATCHED_R_ENV/bin/Rscript"
[[ "$NCORES" -ge 4 ]] || fail "ncores_below_4=$NCORES"
[[ "$LOD_BOOTSTRAPS" -ge 1000 ]] || fail "bootstrap_replicates_below_1000=$LOD_BOOTSTRAPS"
[[ "$MIN_BOOTSTRAP_VALID_FRACTION" == "0.80" ]] || fail "minimum_valid_fraction_changed=$MIN_BOOTSTRAP_VALID_FRACTION"
[[ "$(awk -F '\t' '$1=="status"{print $2}' "$FINAL_STATUS")" == "FINAL_MEMBERSHIP_AND_SCORING_REGIONS_READY" ]] || fail final_integration_status
[[ "$(awk 'NF{n++}END{print n+0}' "$PRIMARY_SCORING_IDS")" -eq 1192 ]] || fail primary_scoring_count
(cd "$FINAL_INTEGRATION/05_release_gate" && sha256sum -c outputs.sha256 >/dev/null) || fail final_integration_checksum_tree
gzip -t "$LOD_MATRIX" || fail lod_matrix_gzip
gzip -t "$TARGET_VAF_MODEL" || fail target_vaf_model_gzip
python3 -m py_compile "$PKG_DIR/scripts/prepare_lod.py"
"$MATCHED_R_ENV/bin/Rscript" -e "parse(file='$PKG_DIR/scripts/fit_lod_resolution.R');cat('R_PARSE=PASS\n')"

echo "PREFLIGHT=PASS primary=1192 ncores=$NCORES bootstraps=$LOD_BOOTSTRAPS min_valid_fraction=$MIN_BOOTSTRAP_VALID_FRACTION"
