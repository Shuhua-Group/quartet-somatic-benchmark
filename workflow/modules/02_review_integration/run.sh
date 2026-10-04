#!/usr/bin/env bash
set -euo pipefail

PKG_DIR=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
MODE=${1:-membership}
if [[ "$MODE" == test ]]; then
  exec bash "$PKG_DIR/tests/run_tests.sh"
fi
: "${PROJECT_ROOT:?source repository config/project.env first}"
OUT=${OUT:-$PROJECT_ROOT/results/review_integration_v0.1.0}

mkdir -p "$OUT"

case "$MODE" in
  compare)
    : "${REVIEWER_A_TSV:?REVIEWER_A_TSV is required}"
    : "${REVIEWER_B_TSV:?REVIEWER_B_TSV is required}"
    : "${IGV_PROVENANCE_KEY:?IGV_PROVENANCE_KEY is required}"
    python3 "$PKG_DIR/scripts/00_build_dual_review_comparison.py" \
      --reviewer-a "$REVIEWER_A_TSV" \
      --reviewer-b "$REVIEWER_B_TSV" \
      --provenance-key "$IGV_PROVENANCE_KEY" \
      --output "$OUT/dual_review_comparison.tsv"
    ;;
  membership)
    : "${DUAL_REVIEW_COMPARISON:?DUAL_REVIEW_COMPARISON is required}"
    : "${ADJUDICATION_FINAL:?ADJUDICATION_FINAL is required}"
    python3 "$PKG_DIR/scripts/01_build_postmanual_membership.py" \
      --comparison "$DUAL_REVIEW_COMPARISON" \
      --adjudication "$ADJUDICATION_FINAL" \
      --output-dir "$OUT/post_manual_membership"
    ;;
  all)
    bash "$PKG_DIR/run.sh" compare
    DUAL_REVIEW_COMPARISON="$OUT/dual_review_comparison.tsv" bash "$PKG_DIR/run.sh" membership
    ;;
  *)
    echo "Usage: bash run.sh {compare|membership|all|test}" >&2
    exit 2
    ;;
esac
