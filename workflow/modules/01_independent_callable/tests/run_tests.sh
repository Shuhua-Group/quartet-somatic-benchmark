#!/usr/bin/env bash
set -Eeuo pipefail
HERE="$(cd "$(dirname "$0")/.." && pwd)"
export DATASETS_TSV="$HERE/config/datasets.tsv"
find "$HERE" -type f ! -name '._*' \( -name '*.sh' -o -name '*.sbatch' \) -print0 | xargs -0 -n1 bash -n
find "$HERE/scripts" -maxdepth 1 -type f ! -name '._*' -name '*.py' -print0 | xargs -0 python3 -m py_compile
bash "$HERE/tests/test_reference_universe.sh"
bash "$HERE/tests/test_depth_to_callable.sh"
bash "$HERE/tests/test_no_leakage.sh"
bash "$HERE/tests/test_lcl6_rg_contract.sh"
bash "$HERE/tests/test_slurm_package_path.sh"
bash "$HERE/tests/test_resource_normalization.sh"
bash "$HERE/tests/test_family_assembly.sh"
echo "PACKAGE_TESTS=PASS"
