#!/usr/bin/env bash
set -Eeuo pipefail
ROOT_DIR="$(cd "$(dirname "$0")/.." && pwd)"; source "$ROOT_DIR/lib/common.sh"
d="$OUT/02_dataset_callable"; [[ "$(find "$d" -mindepth 3 -maxdepth 3 -name completed.txt -size +0c 2>/dev/null | wc -l)" -eq 368 ]] || { echo "ERROR stage02 not complete" >&2; exit 22; }
printf 'dataset_id\tsample\tplatform\tlane\tintervals\tcallable_bp\n' > "$d/dataset_callable_contract.tsv"
while IFS=$'\t' read -r dataset sample platform lane mode template; do
    [[ "$dataset" == dataset_id ]] && continue
    tmp="$d/$dataset/callable.whole_genome.bed.tmp.$$"
    while read -r chrom; do cat "$d/$dataset/$chrom/callable.bed"; done < "$CHROMS" | bedtools sort -i - | bedtools merge -i - > "$tmp"
    mv "$tmp" "$d/$dataset/callable.whole_genome.bed"
    printf '%s\t%s\t%s\t%s\t%s\t%s\n' "$dataset" "$sample" "$platform" "$lane" "$(bed_n "$d/$dataset/callable.whole_genome.bed")" "$(bed_bp "$d/$dataset/callable.whole_genome.bed")" >> "$d/dataset_callable_contract.tsv"
    sha256sum "$d/$dataset/callable.whole_genome.bed" > "$d/$dataset/callable.whole_genome.bed.sha256"
done < "$DATASETS"
sha256sum "$d/dataset_callable_contract.tsv" > "$d/gather.outputs.sha256"; timestamp > "$d/completed.txt"
echo "CALLABLE_GATHER=PASS datasets=16 tasks=368"
