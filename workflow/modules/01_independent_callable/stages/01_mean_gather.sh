#!/usr/bin/env bash
set -Eeuo pipefail
ROOT_DIR="$(cd "$(dirname "$0")/.." && pwd)"; source "$ROOT_DIR/lib/common.sh"
d="$OUT/01_depth_means"; [[ "$(find "$d" -mindepth 3 -maxdepth 3 -name completed.txt -size +0c 2>/dev/null | wc -l)" -eq 368 ]] || { echo "ERROR stage01 not complete" >&2; exit 12; }
printf 'dataset_id\tsample\tplatform\tlane\tdepth_sum\tpositions\tmean_depth\tmaximum_depth\n' > "$d/dataset_depth_contract.tsv"
while IFS=$'\t' read -r dataset sample platform lane mode template; do
    [[ "$dataset" == dataset_id ]] && continue
    read -r total positions <<< "$(awk -F '\t' 'FNR==2{s+=$4;n+=$5}END{printf "%.0f %.0f\n",s,n}' "$d/$dataset"/*/summary.tsv)"
    [[ "$positions" -gt 0 ]] || { echo "ERROR zero positions: $dataset" >&2; exit 12; }
    awk -v d="$dataset" -v s="$sample" -v p="$platform" -v l="$lane" -v t="$total" -v n="$positions" -v m="$MAX_DEPTH_MULTIPLIER" 'BEGIN{OFS="\t";mean=t/n;print d,s,p,l,t,n,mean,mean*m}' >> "$d/dataset_depth_contract.tsv"
done < "$DATASETS"
[[ "$(awk 'NR>1{n++}END{print n+0}' "$d/dataset_depth_contract.tsv")" -eq 16 ]] || exit 12
sha256sum "$d/dataset_depth_contract.tsv" > "$d/gather.outputs.sha256"; timestamp > "$d/completed.txt"
echo "MEAN_GATHER=PASS datasets=16 tasks=368"
