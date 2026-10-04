#!/usr/bin/env bash
set -Eeuo pipefail
PACKAGE_ROOT=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd); export PACKAGE_ROOT
CONFIG=${CONFIG:-$PACKAGE_ROOT/config/project.env}; export CONFIG
cmd=${1:-status}; shift || true
if [[ "$cmd" == test ]]; then
    python3 "$PACKAGE_ROOT/tests/test_build_targets.py"
    exit 0
fi
source "$CONFIG"
case "$cmd" in
    prepare) "$PACKAGE_ROOT/scripts/01_prepare_and_manifest.sh" ;;
    task) "$PACKAGE_ROOT/scripts/02_query_task.sh" "$@" ;;
    smoke)
        task_id=$(awk -F'\t' 'NR>1&&$2=="HIFI"&&$3==30&&$4==17&&$5=="chr22"{print $1}' "$OUT_ROOT/lod/lod_tasks.tsv")
        [[ -n "$task_id" ]] || { echo "ERROR smoke task not found" >&2; exit 3; }
        sbatch --array="$task_id" "$PACKAGE_ROOT/slurm/query_array.sbatch"
        ;;
    smoke-audit) "$PACKAGE_ROOT/scripts/04_smoke_audit.sh" ;;
    submit)
        sbatch --array="1-${EXPECTED_TASKS}%${SLURM_MAX_CONCURRENT}" "$PACKAGE_ROOT/slurm/query_array.sbatch"
        ;;
    status) "$PACKAGE_ROOT/scripts/03_status.sh" ;;
    *) echo "Usage: $0 {test|prepare|task ID|smoke|smoke-audit|submit|status}" >&2; exit 2 ;;
esac
