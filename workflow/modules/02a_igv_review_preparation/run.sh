#!/usr/bin/env bash
set -Eeuo pipefail
PACKAGE_ROOT=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd); export PACKAGE_ROOT
source "$PACKAGE_ROOT/config/project.env"
case "${1:-status}" in
  00) exec "$PACKAGE_ROOT/stages/00_freeze_tracks.sh" ;;
  01) exec "$PACKAGE_ROOT/stages/01_build_review_batches.sh" ;;
  02) exec "$PACKAGE_ROOT/stages/02_render_offline.sh" ;;
  prepare) "$PACKAGE_ROOT/stages/00_freeze_tracks.sh"; "$PACKAGE_ROOT/stages/01_build_review_batches.sh" ;;
  all) "$PACKAGE_ROOT/stages/00_freeze_tracks.sh"; "$PACKAGE_ROOT/stages/01_build_review_batches.sh"; "$PACKAGE_ROOT/stages/02_render_offline.sh" ;;
  status)
    printf 'stage\tstate\tpath\n'
    for x in 00_preflight 01_batches 02_offline_render; do
      state=PENDING; [[ -s "$WORK_ROOT/$x/completed.txt" ]] && state=COMPLETE
      printf '%s\t%s\t%s\n' "$x" "$state" "$WORK_ROOT/$x"
    done ;;
  *) echo "Usage: $0 {00|01|02|prepare|all|status}" >&2; exit 2 ;;
esac
