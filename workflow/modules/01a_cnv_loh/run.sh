#!/usr/bin/env bash
set -Eeuo pipefail
ROOT_DIR="$(cd "$(dirname "$0")" && pwd)"
stage="${1:-}"
case "$stage" in
  test)
    python3 -m py_compile "$ROOT_DIR/scripts/"*.py
    if command -v Rscript >/dev/null 2>&1; then
      Rscript -e "parse(file='$ROOT_DIR/scripts/segment_cbs.R');cat('CNV_LOH_R_PARSE=PASS\\n')"
    else
      echo "CNV_LOH_R_PARSE=DEFERRED_TO_R_CI"
    fi
    ;;
  00) exec "$ROOT_DIR/stages/00_preflight.sh" ;;
  01) exec "$ROOT_DIR/stages/01_depth_task.sh" ;;
  02) exec "$ROOT_DIR/stages/02_baf_task.sh" ;;
  03) exec "$ROOT_DIR/stages/03_gather_and_segment.sh" ;;
  04) exec "$ROOT_DIR/stages/04_build_beds.sh" ;;
  *) echo "usage: $0 {test|00|01|02|03|04}" >&2; exit 2 ;;
esac
