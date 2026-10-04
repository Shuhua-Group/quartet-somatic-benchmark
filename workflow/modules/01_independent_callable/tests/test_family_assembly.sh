#!/usr/bin/env bash
set -Eeuo pipefail
HERE="$(cd "$(dirname "$0")/.." && pwd)"; t="$(mktemp -d)"; trap 'rm -rf "$t"' EXIT
mkdir -p "$t/bin" "$t/out/02_dataset_callable" "$t/out/00_preflight/normalized_resources"
cp "$HERE/tests/mock_bedtools.py" "$t/bin/bedtools"; chmod 750 "$t/bin/bedtools"

while IFS=$'\t' read -r dataset sample platform lane mode template; do
    [[ "$dataset" == dataset_id ]] && continue
    mkdir -p "$t/out/02_dataset_callable/$dataset"
    if [[ "$lane" == linear ]]; then
        printf 'chr1\t0\t80\n' > "$t/out/02_dataset_callable/$dataset/callable.whole_genome.bed"
    else
        printf 'chr1\t20\t100\n' > "$t/out/02_dataset_callable/$dataset/callable.whole_genome.bed"
    fi
done < "$HERE/config/datasets.tsv"
printf 'complete\n' > "$t/out/02_dataset_callable/completed.txt"
printf 'chr1\t90\t95\n' > "$t/out/00_preflight/normalized_resources/cnv_loh_exclusion.bed"
printf 'chr1\t0\t100\n' > "$t/out/00_preflight/normalized_resources/smaht_easy.bed"
printf 'chr1\t0\t0\n' > "$t/out/00_preflight/normalized_resources/smaht_difficult.bed"
printf 'chr1\t30\t40\n' > "$t/out/00_preflight/normalized_resources/smaht_extreme.bed"
printf 'chr1\t0\t50\tDIPLOID\nchr1\t50\t100\tGAIN\n' > "$t/out/00_preflight/normalized_resources/copy_state.bed"

PATH="$t/bin:$PATH" OUT="$t/out" bash "$HERE/stages/03_assemble.sh" >/dev/null
d="$t/out/03_family_masks"
[[ "$(awk '$1=="shared"&&$2=="technical_raw"{print $4}' "$d/region_waterfall.tsv")" -eq 60 ]]
[[ "$(awk '$1=="shared"&&$2=="somatic_eligible"{print $4}' "$d/region_waterfall.tsv")" -eq 50 ]]
[[ "$(awk '$1=="pangenome_rescued"&&$2=="somatic_eligible"{print $4}' "$d/region_waterfall.tsv")" -eq 15 ]]
[[ "$(awk '$1=="linear_specific"&&$2=="somatic_eligible"{print $4}' "$d/region_waterfall.tsv")" -eq 20 ]]
awk -F '\t' '$1=="shared"&&$2=="DIPLOID"&&$3==20{a=1}$1=="shared"&&$2=="GAIN"&&$3==30{b=1}END{exit !(a&&b)}' "$d/copy_state_coverage.tsv"
grep -q $'eligible_overlap_negative_exclusions\t0' "$d/invariants.tsv"
echo "TEST_FAMILY_ASSEMBLY=PASS"
