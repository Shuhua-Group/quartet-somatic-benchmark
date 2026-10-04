#!/usr/bin/env bash
set -Eeuo pipefail
ROOT_DIR="$(cd "$(dirname "$0")/.." && pwd)"; source "$ROOT_DIR/lib/common.sh"
task_id="${1:?task ID required}"; IFS=$'\t' read -r _ dataset sample platform lane chrom bam <<< "$(task_row "$task_id")"
d="$OUT/01_depth_means/$dataset/$chrom"; mkdir -p "$d"; [[ -s "$d/completed.txt" ]] && exit 0
bed="$OUT/00_preflight/universe_by_chrom/$chrom.bed"; need_file "$bam"; need_file "$bed"
tmp="$d/summary.tsv.tmp.$$"; expected="$(bed_bp "$bed")"
samtools depth -a -d 0 -q "$MIN_BASEQ" -Q "$MIN_MAPQ" -G "$EXCLUDE_FLAGS" -b "$bed" "$bam" |
    python3 "$ROOT_DIR/scripts/depth_summary.py" |
    awk -v id="$task_id" -v d="$dataset" -v c="$chrom" -v e="$expected" 'BEGIN{OFS="\t";print "task_id","dataset_id","chrom","depth_sum","positions","expected_positions"}{print id,d,c,$1,$2,e}' > "$tmp"
awk -F '\t' 'NR==2&&$5==$6&&$5>0{ok=1}END{exit !ok}' "$tmp" || { echo "ERROR depth row closure failed: task $task_id $dataset $chrom" >&2; exit 11; }
mv "$tmp" "$d/summary.tsv"; sha256sum "$d/summary.tsv" > "$d/outputs.sha256"; timestamp > "$d/completed.txt"
echo "MEAN_TASK=PASS task_id=$task_id dataset=$dataset chrom=$chrom"
