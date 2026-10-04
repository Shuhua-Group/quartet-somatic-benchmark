#!/usr/bin/env bash
set -Eeuo pipefail
PKG_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
case "${1:-all}" in
  all) bash "$PKG_DIR/scripts/run_integration.sh" ;;
  test) bash "$PKG_DIR/tests/run_tests.sh" ;;
  *) echo "Usage: bash run.sh {all|test}" >&2; exit 2 ;;
esac
