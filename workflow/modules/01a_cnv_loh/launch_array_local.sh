#!/usr/bin/env bash
set -Eeuo pipefail
ROOT_DIR="$(cd "$(dirname "$0")" && pwd)"; cd "$ROOT_DIR"; stage="${1:?01 or 02}"; max="${MAX_PARALLEL:-3}"; [[ "$stage" == 01 || "$stage" == 02 ]] || { echo 'stage must be 01 or 02' >&2; exit 2; }
mkdir -p logs
seq 0 22 | xargs -P "$max" -n1 bash -c 'i="$1"; TASK_ID="$i" "$0/run.sh" '"$stage"' >"$0/logs/stage'"$stage"'.${i}.out" 2>"$0/logs/stage'"$stage"'.${i}.err"' "$ROOT_DIR"
echo "PASS stage=$stage tasks=23"
