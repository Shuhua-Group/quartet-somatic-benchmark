#!/usr/bin/env bash
set -Eeuo pipefail
PKG="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
CONFIG=${CANDIDATE_CONFIG:-$PKG/config/scientific_contract.yaml}

case "${1:-help}" in
  test)
    find "$PKG/scripts" -type f -name '*.py' -print0 | xargs -0 python3 -m py_compile
    if python3 -c 'import scipy, yaml' >/dev/null 2>&1; then
      python3 "$PKG/tests/test_decision_core.py"
    else
      echo "CANDIDATE_DECISION_CORE=SKIP_MISSING_DECLARED_SCIPY_OR_PYYAML"
    fi
    ;;
  collect)
    python3 "$PKG/scripts/collect_candidates.py" --config "$CONFIG" --manifest "${VCF_MANIFEST:?}" --coordinate GRCh38 --outdir "${CANDIDATE_OUT:?}"
    ;;
  count)
    python3 "$PKG/scripts/count_evidence.py" --config "$CONFIG" --bam-manifest "${EVIDENCE_BAMS:?}" --candidates "${CANDIDATES:?}" --coordinate GRCh38 --output "${EVIDENCE_OUT:?}"
    ;;
  classify)
    python3 "$PKG/scripts/classify_candidates.py" --config "$CONFIG" --evidence "${EVIDENCE:?}" --provenance "${PROVENANCE:?}" --manual-sheet "${MANUAL_SHEET:?}" --output "${CLASSIFICATION_OUT:?}"
    ;;
  threshold)
    python3 "$PKG/scripts/threshold_sensitivity.py" --config "$CONFIG" --lane-decisions "${LANE_DECISIONS:?}" --output "${THRESHOLD_OUT:?}"
    ;;
  *) echo "usage: bash run.sh {test|collect|count|classify|threshold}" >&2; exit 2 ;;
esac
