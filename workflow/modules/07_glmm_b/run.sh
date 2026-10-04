#!/usr/bin/env bash
set -Eeuo pipefail
PKG_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
case "${1:-help}" in
    test) bash "$PKG_DIR/tests/run_tests.sh" ;;
    preflight) bash "$PKG_DIR/scripts/preflight.sh" ;;
    all) bash "$PKG_DIR/scripts/run_all.sh" ;;
    *) echo "usage: bash run.sh {test|preflight|all}" >&2; exit 2 ;;
esac
