#!/usr/bin/env bash
set -Eeuo pipefail
PKG_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
MODE="${1:-help}"
case "$MODE" in
    test) bash "$PKG_DIR/tests/run_tests.sh" ;;
    preflight) bash "$PKG_DIR/scripts/preflight.sh" ;;
    all) bash "$PKG_DIR/scripts/run_lod_resolution.sh" ;;
    *) echo "usage: bash run.sh {test|preflight|all}" >&2; exit 2 ;;
esac
