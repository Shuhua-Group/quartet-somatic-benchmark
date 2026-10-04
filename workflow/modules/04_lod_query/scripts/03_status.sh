#!/usr/bin/env bash
set -Eeuo pipefail
source "$CONFIG"
manifest="$OUT_ROOT/lod/lod_tasks.tsv"
[[ -s "$manifest" ]] || { echo "ERROR manifest missing" >&2; exit 3; }
expected=$(($(wc -l < "$manifest")-1))
done_count=$(find "$OUT_ROOT/lod/query" -type f -name completed.txt 2>/dev/null | wc -l)
vcf_count=$(find "$OUT_ROOT/lod/query" -type f -name query.vcf.gz -size +0c 2>/dev/null | wc -l)
error_count=$(find "$OUT_ROOT/lod/logs" -type f -name '*.err' -size +0c 2>/dev/null | wc -l)
printf 'metric\tvalue\nexpected_tasks\t%d\ncompleted_tasks\t%d\nnonempty_vcf\t%d\nnonempty_error_logs\t%d\n' "$expected" "$done_count" "$vcf_count" "$error_count"
printf 'progress\t'; awk -v d="$done_count" -v e="$expected" 'BEGIN{printf "%.2f%%\n",100*d/e}'

