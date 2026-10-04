#!/usr/bin/env bash
set -Eeuo pipefail
PKG=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)

case "${1:-all}" in
  test)
    python3 -m py_compile "$PKG/scripts/prepare_glmm_b.py"
    if command -v Rscript >/dev/null 2>&1; then
      Rscript -e "parse(file='$PKG/scripts/run_glmm_b.R');cat('GLMM_B_SOURCE_R_PARSE=PASS\n')"
    else
      echo "GLMM_B_SOURCE_R_PARSE=DEFERRED_TO_R_CI"
    fi
    bash -n "$PKG/scripts/run_glmm_b.sh"
    ;;
  all)
    : "${PROJECT_ROOT:?export PROJECT_ROOT}"
    : "${FINAL_INTEGRATION:?export FINAL_INTEGRATION}"
    : "${TARGET_VAF_MODEL:?export TARGET_VAF_MODEL}"
    : "${MATCHED_R_ENV:?export MATCHED_R_ENV}"
    export PRIMARY_MEMBERSHIP_IDS=${PRIMARY_MEMBERSHIP_IDS:-$FINAL_INTEGRATION/02_registry/LCL5.primary.membership.ids.txt}
    export PRIMARY_SCORING_IDS=${PRIMARY_SCORING_IDS:-$FINAL_INTEGRATION/02_registry/LCL5.primary.scoring.ids.txt}
    export OUT_BASE=${GLMM_B_SOURCE_OUT_BASE:-$PROJECT_ROOT/results/glmm_b_source}
    export NCORES=${NCORES:-4}
    bash "$PKG/scripts/run_glmm_b.sh"
    ;;
  *) echo "usage: bash run.sh {test|all}" >&2; exit 2 ;;
esac
