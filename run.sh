#!/usr/bin/env bash
set -Eeuo pipefail

ROOT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
PUBLIC_CONFIG="$ROOT_DIR/config/project.env"

load_public_config() {
    [[ -s "$PUBLIC_CONFIG" ]] || {
        echo "ERROR missing config/project.env; copy config/project.env.example and edit it" >&2
        exit 2
    }
    # shellcheck disable=SC1090
    set -a
    source "$PUBLIC_CONFIG"
    set +a
    : "${PROJECT_ROOT:?PROJECT_ROOT is required}"
}

run_module() {
    local module="$1" mode="$2"
    load_public_config
    bash "$ROOT_DIR/$module/run.sh" "$mode"
}

case "${1:-help}" in
    test) bash "$ROOT_DIR/tests/run_all.sh" ;;
    preflight) bash "$ROOT_DIR/tests/public_release_audit.sh" ;;
    candidate-test) bash "$ROOT_DIR/workflow/modules/00_candidate_evidence/run.sh" test ;;
    cnv-loh-preflight) run_module workflow/modules/01a_cnv_loh 00 ;;
    cnv-loh-test) bash "$ROOT_DIR/workflow/modules/01a_cnv_loh/run.sh" test ;;
    igv-review-prepare) run_module workflow/modules/02a_igv_review_preparation prepare ;;
    callable-test) run_module workflow/modules/01_independent_callable test ;;
    callable-preflight) run_module workflow/modules/01_independent_callable preflight ;;
    review-compare) run_module workflow/modules/02_review_integration compare ;;
    review) run_module workflow/modules/02_review_integration all ;;
    membership-test) run_module workflow/modules/03_membership_release test ;;
    membership) run_module workflow/modules/03_membership_release all ;;
    lod-query-prepare) run_module workflow/modules/04_lod_query prepare ;;
    lod-query-test) bash "$ROOT_DIR/workflow/modules/04_lod_query/run.sh" test ;;
    lod-matrix-test) run_module workflow/modules/04a_lod_detection_matrix test ;;
    lod-matrix) run_module workflow/modules/04a_lod_detection_matrix all ;;
    lod-model-test) run_module workflow/modules/05_lod_model test ;;
    lod-model) run_module workflow/modules/05_lod_model all ;;
    glmm-a) run_module workflow/modules/06_glmm_a all ;;
    glmm-a-test) bash "$ROOT_DIR/workflow/modules/06_glmm_a/run.sh" test ;;
    glmm-b-test) run_module workflow/modules/07_glmm_b test ;;
    glmm-b-source-test) run_module workflow/modules/07a_glmm_b_source test ;;
    glmm-b-source) run_module workflow/modules/07a_glmm_b_source all ;;
    glmm-b) run_module workflow/modules/07_glmm_b all ;;
    reference-sensitivity) run_module workflow/modules/08_reference_sensitivity all ;;
    reference-change-test) bash "$ROOT_DIR/workflow/modules/08a_paired_reference_change/run.sh" test ;;
    reference-change) run_module workflow/modules/08a_paired_reference_change all ;;
    annotation-test) run_module workflow/modules/09_annotation test ;;
    annotation) run_module workflow/modules/09_annotation all ;;
    validation-test) bash "$ROOT_DIR/workflow/modules/10_independent_validation/run.sh" test ;;
    help|*)
        cat <<'EOF'
usage: bash run.sh COMMAND

Quality gates:
  test | preflight

Production modules:
  cnv-loh-preflight | callable-preflight | igv-review-prepare | review-compare | review | membership
  lod-query-prepare | lod-matrix | lod-model | glmm-a | glmm-b-source | glmm-b
  reference-sensitivity | reference-change | annotation

Module tests:
  candidate-test | cnv-loh-test | callable-test | lod-query-test | lod-matrix-test
  membership-test | lod-model-test | glmm-a-test | glmm-b-source-test | glmm-b-test
  reference-change-test | annotation-test | validation-test
EOF
        [[ "${1:-help}" == help ]] || exit 2
        ;;
esac
