#!/usr/bin/env bash
set -Eeuo pipefail
ROOT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
export PYTHONDONTWRITEBYTECODE=1

clean_generated_python_cache() {
    find "$ROOT_DIR" -type f -name '*.pyc' -delete
    find "$ROOT_DIR" -type d -name '__pycache__' -empty -delete
}
clean_generated_python_cache
trap clean_generated_python_cache EXIT

bash "$ROOT_DIR/tests/public_release_audit.sh"

while IFS= read -r script; do
    bash -n "$script"
done < <(find "$ROOT_DIR" -type f \( -name '*.sh' -o -name '*.sbatch' \) | sort)
echo "SHELL_PARSE=PASS"

while IFS= read -r script; do
    python3 - "$script" <<'PY'
import pathlib, sys
path = pathlib.Path(sys.argv[1])
compile(path.read_text(encoding="utf-8"), str(path), "exec")
PY
done < <(find "$ROOT_DIR" -type f -name '*.py' | sort)
echo "PYTHON_PARSE=PASS"

if python3 -c 'import yaml' 2>/dev/null; then
    python3 - "$ROOT_DIR/.github/workflows/ci.yml" <<'PY'
import sys, yaml
with open(sys.argv[1], encoding="utf-8") as handle:
    data = yaml.safe_load(handle)
assert isinstance(data, dict) and "jobs" in data
print("CI_YAML_PARSE=PASS")
PY
else
    ruby -e 'require "yaml"; data = YAML.load_file(ARGV.fetch(0)); abort unless data.is_a?(Hash) && data.key?("jobs"); puts "CI_YAML_PARSE=PASS"' \
        "$ROOT_DIR/.github/workflows/ci.yml"
fi

bash "$ROOT_DIR/workflow/modules/00_candidate_evidence/run.sh" test
bash "$ROOT_DIR/workflow/modules/01a_cnv_loh/run.sh" test
bash "$ROOT_DIR/workflow/modules/02a_igv_review_preparation/tests/smoke_test.sh"
bash "$ROOT_DIR/workflow/modules/02_review_integration/run.sh" test
bash "$ROOT_DIR/workflow/modules/04a_lod_detection_matrix/run.sh" test
bash "$ROOT_DIR/workflow/modules/04_lod_query/run.sh" test
bash "$ROOT_DIR/workflow/modules/01_independent_callable/tests/run_tests.sh"
bash "$ROOT_DIR/workflow/modules/03_membership_release/tests/run_tests.sh"
bash "$ROOT_DIR/workflow/modules/05_lod_model/tests/run_tests.sh"
bash "$ROOT_DIR/workflow/modules/06_glmm_a/run.sh" test
bash "$ROOT_DIR/workflow/modules/07a_glmm_b_source/run.sh" test
bash "$ROOT_DIR/workflow/modules/07_glmm_b/tests/run_tests.sh"
bash "$ROOT_DIR/workflow/modules/08_reference_sensitivity/run.sh" test
bash "$ROOT_DIR/workflow/modules/08a_paired_reference_change/run.sh" test
bash "$ROOT_DIR/workflow/modules/09_annotation/tests/run_tests.sh"
bash "$ROOT_DIR/workflow/modules/10_independent_validation/run.sh" test

python3 "$ROOT_DIR/tests/test_score_positive.py"

echo "PUBLIC_REPOSITORY_TESTS=PASS"
