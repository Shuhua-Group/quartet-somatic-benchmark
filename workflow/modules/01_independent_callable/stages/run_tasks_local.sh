#!/usr/bin/env bash
set -Eeuo pipefail
ROOT_DIR="$(cd "$(dirname "$0")/.." && pwd)"; source "$ROOT_DIR/lib/common.sh"
stage="${1:?mean or callable required}"
case "$stage" in
    mean) script="$ROOT_DIR/stages/01_mean_task.sh" ;;
    callable) script="$ROOT_DIR/stages/02_callable_task.sh" ;;
    *) echo "ERROR invalid stage: $stage" >&2; exit 2 ;;
esac
seq 1 368 | xargs -n 1 -P "$LOCAL_PARALLEL_TASKS" "$script"
