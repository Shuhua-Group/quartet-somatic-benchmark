#!/usr/bin/env bash
set -Eeuo pipefail
HERE="$(cd "$(dirname "$0")/.." && pwd)"
python3 "$HERE/scripts/audit_no_leakage.py" --root "$HERE"
echo "TEST_NO_LEAKAGE=PASS"
