#!/usr/bin/env bash
set -Eeuo pipefail
PKG_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
source "$PKG_DIR/config/project.env"
fail(){ echo "PREFLIGHT=FAIL reason=$*" >&2; exit 90; }
need(){ [[ -s "$1" ]] || fail "missing_or_empty=$1"; }

for command_name in bash awk gzip sha256sum python3; do
    command -v "$command_name" >/dev/null 2>&1 || fail "missing_command=$command_name"
done
need "$GLMM_B_INPUT"
need "$GLMM_B_CHECKSUM"
need "$GLMM_B_COMPLETED"
need "$GLMM_B_MODELS/model_gate_summary.tsv"
need "$GLMM_B_MODELS/STATUS.tsv"
[[ -x "$MATCHED_R_ENV/bin/Rscript" ]] || fail "matched_R_missing=$MATCHED_R_ENV/bin/Rscript"
[[ "$NCORES" -ge 4 ]] || fail "ncores_below_4=$NCORES"
[[ "$UNIT_BOOTSTRAPS" -ge 10000 ]] || fail "unit_bootstraps_below_10000=$UNIT_BOOTSTRAPS"
[[ "$(find "$GLMM_B_MODELS" -maxdepth 1 -type f -name '*.rds' | wc -l | tr -d ' ')" -eq 6 ]] || fail rds_count
sha256sum -c "$GLMM_B_CHECKSUM" >/dev/null || fail glmm_b_checksum_tree
gzip -t "$GLMM_B_INPUT" || fail glmm_b_input_gzip
DECOMPRESSED_SHA256="$(gzip -dc "$GLMM_B_INPUT" | sha256sum | awk '{print $1}')"
[[ "$DECOMPRESSED_SHA256" == "69dca13735184850419edd1614fbc2af645cd92f5c84735c3db253f7537a83d4" ]] || fail "glmm_b_input_content_sha256=$DECOMPRESSED_SHA256"
python3 -m py_compile "$PKG_DIR/scripts/exact_unit_analysis.py" "$PKG_DIR/scripts/validate_results.py"
"$MATCHED_R_ENV/bin/Rscript" -e "invisible(parse(file='$PKG_DIR/scripts/audit_glmm_b.R'));cat('R_PARSE=PASS\n')"
echo "PREFLIGHT=PASS source_rows=69136 variants=1192 content_sha256=$DECOMPRESSED_SHA256 ncores=$NCORES unit_bootstraps=$UNIT_BOOTSTRAPS"
