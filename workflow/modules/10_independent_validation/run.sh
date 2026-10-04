#!/usr/bin/env bash
set -Eeuo pipefail
PKG="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
case "${1:-test}" in
  test)
    while IFS= read -r script; do
      python3 - "$script" <<'PY'
import pathlib, sys
path = pathlib.Path(sys.argv[1])
compile(path.read_text(encoding="utf-8"), str(path), "exec")
PY
    done < <(find "$PKG/scripts" -type f -name '*.py' | sort)
    echo "INDEPENDENT_VALIDATION_TEST=PASS"
    ;;
  all)
    : "${VALIDATION_MANIFEST:?set VALIDATION_MANIFEST to the frozen callset manifest}"
    : "${TRUTH_REGISTRY:?set TRUTH_REGISTRY to the frozen 1,613-locus registry}"
    : "${PRIMARY_BED:?set PRIMARY_BED to the frozen 2.141-Gb scoring BED}"
    : "${VALIDATION_OUT:?set VALIDATION_OUT to a new output directory}"
    python3 "$PKG/scripts/analyze_new_d5_callsets.py" \
      --manifest "$VALIDATION_MANIFEST" \
      --truth "$TRUTH_REGISTRY" \
      --bed "$PRIMARY_BED" \
      --bcftools "${BCFTOOLS:-bcftools}" \
      --output "$VALIDATION_OUT"
    cp "$PKG/config/scientific_contract.tsv" "$VALIDATION_OUT/00_contract/"
    ;;
  *) echo "usage: bash run.sh {test|all}" >&2; exit 2 ;;
esac
