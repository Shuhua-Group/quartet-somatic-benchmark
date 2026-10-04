#!/usr/bin/env bash
set -Eeuo pipefail
ROOT_DIR="$(cd "$(dirname "$0")/.." && pwd)"; source "$ROOT_DIR/lib/common.sh"
task_id="${1:?task ID required}"; IFS=$'\t' read -r _ dataset sample platform lane chrom bam <<< "$(task_row "$task_id")"
d="$OUT/02_dataset_callable/$dataset/$chrom"; mkdir -p "$d"; [[ -s "$d/completed.txt" ]] && exit 0
minimum="$MIN_DEPTH_NGS"; [[ "$platform" == HiFi ]] && minimum="$MIN_DEPTH_HIFI"
maximum="$(awk -F '\t' -v x="$dataset" 'NR>1&&$1==x{print $8}' "$OUT/01_depth_means/dataset_depth_contract.tsv")"
[[ -n "$maximum" ]] || { echo "ERROR maximum depth missing: $dataset" >&2; exit 21; }
bed="$OUT/00_preflight/universe_by_chrom/$chrom.bed"; tmp="$d/callable.bed.tmp.$$"
samtools depth -a -d 0 -q "$MIN_BASEQ" -Q "$MIN_MAPQ" -G "$EXCLUDE_FLAGS" -b "$bed" "$bam" |
    python3 "$ROOT_DIR/scripts/depth_to_callable.py" --minimum "$minimum" --maximum "$maximum" > "$tmp"
mv "$tmp" "$d/callable.bed"
printf 'task_id\tdataset_id\tchrom\tminimum_depth\tmaximum_depth\tuniverse_bp\tcallable_bp\n%s\t%s\t%s\t%s\t%s\t%s\t%s\n' "$task_id" "$dataset" "$chrom" "$minimum" "$maximum" "$(bed_bp "$bed")" "$(bed_bp "$d/callable.bed")" > "$d/qc.tsv"
sha256sum "$d/callable.bed" "$d/qc.tsv" > "$d/outputs.sha256"; timestamp > "$d/completed.txt"
echo "CALLABLE_TASK=PASS task_id=$task_id dataset=$dataset chrom=$chrom"
