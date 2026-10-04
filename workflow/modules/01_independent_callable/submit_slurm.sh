#!/usr/bin/env bash
set -Eeuo pipefail
HERE="$(cd "$(dirname "$0")" && pwd)"; source "$HERE/lib/common.sh"
need_cmd sbatch
cd "$HERE"; mkdir -p slurm_logs

# Preflight is intentionally synchronous: no compute is submitted until the
# reference universe, all 368 BAM resolutions and no-leakage gate pass.
bash "$HERE/run.sh" preflight
exec bash "$HERE/submit_after_preflight.sh"
