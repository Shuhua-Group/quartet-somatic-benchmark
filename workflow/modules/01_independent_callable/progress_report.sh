#!/usr/bin/env bash
set -Eeuo pipefail
HERE="$(cd "$(dirname "$0")" && pwd)"; source "$HERE/lib/common.sh"
report="${1:-$PROJECT_ROOT/Quartet_callable_v032_progress_$(date +%Y%m%d_%H%M%S).txt}"
{
    echo "===== INDEPENDENT SOMATIC CALLABLE v0.3.2 ====="
    timestamp; hostname
    bash "$HERE/run.sh" status
    echo
    echo "===== NONEMPTY ERRORS ====="
    find "$HERE/slurm_logs" -type f -name '*.err' -size +0c -printf '%TY-%Tm-%Td %TH:%TM\t%s\t%p\n' 2>/dev/null | sort | tail -50 || true
    echo
    echo "===== SLURM SUBMISSION ====="
    [[ -s "$HERE/slurm_submission.latest.tsv" ]] && cat "$HERE/slurm_submission.latest.tsv" || echo NOT_SUBMITTED
    echo
    echo "===== ACTIVE JOBS ====="
    if command -v squeue >/dev/null 2>&1; then squeue -u "$USER" -o '%.18i %.20j %.2t %.10M %.6D %R' | grep -E 'JOBID|Qv3_' || true; else echo SQUEUE_UNAVAILABLE; fi
    echo
    echo "===== RELEASE OUTPUTS ====="
    if [[ -s "$OUT/04_release_gate/STATUS.tsv" ]]; then
        cat "$OUT/04_release_gate/STATUS.tsv"
        sha256sum -c "$OUT/04_release_gate/outputs.sha256"
    else
        echo RELEASE_NOT_READY
    fi
} > "$report" 2>&1
echo "REPORT=$report"
cat "$report"
