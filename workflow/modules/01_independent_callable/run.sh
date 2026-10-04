#!/usr/bin/env bash
set -Eeuo pipefail
HERE="$(cd "$(dirname "$0")" && pwd)"
mode="${1:-status}"
case "$mode" in
    preflight) exec bash "$HERE/stages/00_preflight.sh" ;;
    mean-task) exec bash "$HERE/stages/01_mean_task.sh" "${2:?task ID required}" ;;
    mean-local) exec bash "$HERE/stages/run_tasks_local.sh" mean ;;
    mean-gather) exec bash "$HERE/stages/01_mean_gather.sh" ;;
    callable-task) exec bash "$HERE/stages/02_callable_task.sh" "${2:?task ID required}" ;;
    callable-local) exec bash "$HERE/stages/run_tasks_local.sh" callable ;;
    callable-gather) exec bash "$HERE/stages/02_callable_gather.sh" ;;
    assemble) exec bash "$HERE/stages/03_assemble.sh" ;;
    gate) exec bash "$HERE/stages/04_release_gate.sh" ;;
    status) exec bash "$HERE/stages/09_status.sh" ;;
    test) exec bash "$HERE/tests/run_tests.sh" ;;
    all-local)
        bash "$HERE/stages/00_preflight.sh"
        bash "$HERE/stages/run_tasks_local.sh" mean
        bash "$HERE/stages/01_mean_gather.sh"
        bash "$HERE/stages/run_tasks_local.sh" callable
        bash "$HERE/stages/02_callable_gather.sh"
        bash "$HERE/stages/03_assemble.sh"
        bash "$HERE/stages/04_release_gate.sh"
        ;;
    *)
        echo "Usage: $0 {preflight|mean-task ID|mean-local|mean-gather|callable-task ID|callable-local|callable-gather|assemble|gate|status|test|all-local}" >&2
        exit 2
        ;;
esac
