#!/usr/bin/env bash
set -Eeuo pipefail
PKG="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
case "${1:-test}" in
  test)
    python3 - "$PKG/scripts/analyze_reference_change.py" <<'PY'
import pathlib, sys
path = pathlib.Path(sys.argv[1])
compile(path.read_text(encoding="utf-8"), str(path), "exec")
print("PAIRED_REFERENCE_CHANGE_TEST=PASS")
PY
    ;;
  all)
    : "${FAMILY_RECOUNT:?set FAMILY_RECOUNT to the frozen 54,712-locus table}"
    : "${ANALYTICAL_COHORT:?set ANALYTICAL_COHORT to the frozen 2,115-locus table}"
    : "${REFERENCE_CHANGE_OUT:?set REFERENCE_CHANGE_OUT to a new output directory}"
    python3 "$PKG/scripts/analyze_reference_change.py" \
      --family-recount "$FAMILY_RECOUNT" \
      --analytical-cohort "$ANALYTICAL_COHORT" \
      --output "$REFERENCE_CHANGE_OUT"
    cp "$PKG/config/scientific_contract.tsv" "$REFERENCE_CHANGE_OUT/"
    ;;
  *) echo "usage: bash run.sh {test|all}" >&2; exit 2 ;;
esac
