#!/usr/bin/env bash
set -Eeuo pipefail
PKG="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
MODE=${1:-all}
if [[ "$MODE" == test ]]; then
  python3 - "$PKG/scripts/reference_sensitivity.py" <<'PY'
import pathlib, sys
path = pathlib.Path(sys.argv[1])
compile(path.read_text(encoding="utf-8"), str(path), "exec")
PY
  echo "REFERENCE_SENSITIVITY_TEST=PASS"
  exit 0
fi
: "${PROJECT_ROOT:?source repository config/project.env first}"
: "${FINAL_INTEGRATION:?FINAL_INTEGRATION frozen release directory is required}"
: "${LOD_DETECTION_MATRIX:?LOD_DETECTION_MATRIX is required}"
: "${TARGET_VAF_MODEL:?TARGET_VAF_MODEL is required}"
OUT=${REFERENCE_SENSITIVITY_OUT:-$PROJECT_ROOT/results/reference_specific_sensitivity}

case "$MODE" in
  all)
    [[ ! -e "$OUT" ]] || { echo "ERROR refusing to overwrite: $OUT" >&2; exit 2; }
    mkdir -p "$OUT/contract"
    python3 "$PKG/scripts/reference_sensitivity.py" \
      --registry "$FINAL_INTEGRATION/02_registry/LCL5.final_membership_registry.GRCh38.tsv" \
      --matrix "$LOD_DETECTION_MATRIX" \
      --target-model "$TARGET_VAF_MODEL" \
      --output "$OUT"
    cp "$PKG/config/scientific_contract.tsv" "$OUT/contract/"
    (cd "$OUT" && find . -type f ! -name outputs.sha256 -print0 | sort -z | xargs -0 sha256sum > outputs.sha256 && sha256sum -c outputs.sha256)
    date -Is > "$OUT/completed.txt"
    ;;
  *) echo "usage: bash run.sh {all|test}" >&2; exit 2 ;;
esac
