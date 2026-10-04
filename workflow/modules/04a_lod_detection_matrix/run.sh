#!/usr/bin/env bash
set -Eeuo pipefail
PKG=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)

case "${1:-all}" in
  test)
    python3 -m py_compile "$PKG/scripts/common.py" "$PKG/scripts/build_lod_detection_matrix.py"
    echo "LOD_MATRIX_TEST=PASS"
    ;;
  all)
    : "${LOD_SITES:?export LOD_SITES}"
    : "${LOD_TASKS:?export LOD_TASKS}"
    : "${LOD_QUERY_ROOT:?export LOD_QUERY_ROOT}"
    : "${LOD_MATRIX_OUT:?export LOD_MATRIX_OUT}"
    [[ ! -e "$LOD_MATRIX_OUT/completed.txt" ]] || { echo "LOD_MATRIX=ALREADY_COMPLETE"; exit 0; }
    mkdir -p "$LOD_MATRIX_OUT"
    python3 "$PKG/scripts/build_lod_detection_matrix.py" \
      --sites "$LOD_SITES" \
      --tasks "$LOD_TASKS" \
      --query-root "$LOD_QUERY_ROOT" \
      --bcftools "${BCFTOOLS:-bcftools}" \
      --expected-sites 1613 \
      --expected-tasks 391 \
      --expected-design-cells 17 \
      --expected-matrix-rows 27421 \
      --outdir "$LOD_MATRIX_OUT"
    find "$LOD_MATRIX_OUT" -type f ! -name outputs.sha256 ! -name completed.txt -print0 | sort -z | xargs -0 sha256sum > "$LOD_MATRIX_OUT/outputs.sha256"
    date -Is > "$LOD_MATRIX_OUT/completed.txt"
    echo "LOD_DETECTION_MATRIX_RELEASE=PASS output=$LOD_MATRIX_OUT"
    ;;
  *) echo "usage: bash run.sh {test|all}" >&2; exit 2 ;;
esac
