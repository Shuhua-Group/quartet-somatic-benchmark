#!/usr/bin/env bash
set -Eeuo pipefail
ROOT_DIR="$(cd "$(dirname "$0")/.." && pwd)"; source "$ROOT_DIR/lib/common.sh"
mean_n="$(find "$OUT/01_depth_means" -mindepth 3 -maxdepth 3 -name completed.txt -size +0c 2>/dev/null | wc -l)"
call_n="$(find "$OUT/02_dataset_callable" -mindepth 3 -maxdepth 3 -name completed.txt -size +0c 2>/dev/null | wc -l)"
printf 'metric\tvalue\nmean_tasks\t%s/368\ncallable_tasks\t%s/368\n' "$mean_n" "$call_n"
for spec in preflight:00_preflight mean_gather:01_depth_means callable_gather:02_dataset_callable assemble:03_family_masks release:04_release_gate; do
    label="${spec%%:*}"; dir="${spec#*:}"; [[ -s "$OUT/$dir/completed.txt" ]] && value=COMPLETE || value=NOT_COMPLETE
    printf '%s\t%s\n' "$label" "$value"
done
if [[ -s "$OUT/04_release_gate/STATUS.tsv" ]]; then cat "$OUT/04_release_gate/STATUS.tsv"; fi
