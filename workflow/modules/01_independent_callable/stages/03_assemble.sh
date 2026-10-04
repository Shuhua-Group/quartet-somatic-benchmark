#!/usr/bin/env bash
set -Eeuo pipefail
ROOT_DIR="$(cd "$(dirname "$0")/.." && pwd)"; source "$ROOT_DIR/lib/common.sh"
need_cmd bedtools
[[ -s "$OUT/02_dataset_callable/completed.txt" ]] || { echo "ERROR stage02 gather incomplete" >&2; exit 31; }
d="$OUT/03_family_masks"; mkdir -p "$d"

linear=(); graph=()
while IFS=$'\t' read -r dataset sample platform lane mode template; do
    [[ "$dataset" == dataset_id ]] && continue
    f="$OUT/02_dataset_callable/$dataset/callable.whole_genome.bed"; need_file "$f"
    [[ "$lane" == linear ]] && linear+=("$f") || graph+=("$f")
done < "$DATASETS"
[[ "${#linear[@]}" -eq 8 && "${#graph[@]}" -eq 8 ]] || { echo "ERROR family membership not 8 plus 8" >&2; exit 31; }

bedtools multiinter -i "${linear[@]}" | awk 'BEGIN{OFS="\t"}$4==8{print $1,$2,$3}' | bedtools merge -i - > "$d/linear_family.technical.bed"
bedtools multiinter -i "${graph[@]}" | awk 'BEGIN{OFS="\t"}$4==8{print $1,$2,$3}' | bedtools merge -i - > "$d/graph_family.technical.bed"
need_file "$d/linear_family.technical.bed"; need_file "$d/graph_family.technical.bed"

bedtools intersect -a "$d/linear_family.technical.bed" -b "$d/graph_family.technical.bed" | bedtools sort -i - | bedtools merge -i - > "$d/shared.technical.raw.bed"
bedtools subtract -a "$d/graph_family.technical.bed" -b "$d/linear_family.technical.bed" | bedtools sort -i - | bedtools merge -i - > "$d/pangenome_rescued.technical.raw.bed"
bedtools subtract -a "$d/linear_family.technical.bed" -b "$d/graph_family.technical.bed" | bedtools sort -i - | bedtools merge -i - > "$d/linear_specific.technical.raw.bed"

cat "$OUT/00_preflight/normalized_resources/smaht_extreme.bed" "$OUT/00_preflight/normalized_resources/cnv_loh_exclusion.bed" | bedtools sort -i - | bedtools merge -i - > "$d/negative_exclusions.union.bed"

for label in shared pangenome_rescued linear_specific; do
    raw="$d/$label.technical.raw.bed"; eligible="$d/$label.somatic_eligible.bed"
    bedtools subtract -a "$raw" -b "$d/negative_exclusions.union.bed" | bedtools sort -i - | bedtools merge -i - > "$eligible"
done

linear_bp="$(bed_bp "$d/linear_family.technical.bed")"; graph_bp="$(bed_bp "$d/graph_family.technical.bed")"
shared_raw_bp="$(bed_bp "$d/shared.technical.raw.bed")"; rescued_raw_bp="$(bed_bp "$d/pangenome_rescued.technical.raw.bed")"; specific_raw_bp="$(bed_bp "$d/linear_specific.technical.raw.bed")"
[[ "$linear_bp" -eq $((shared_raw_bp + specific_raw_bp)) ]] || { echo "ERROR linear partition invariant" >&2; exit 32; }
[[ "$graph_bp" -eq $((shared_raw_bp + rescued_raw_bp)) ]] || { echo "ERROR graph partition invariant" >&2; exit 32; }
for pair in "shared.technical.raw.bed|pangenome_rescued.technical.raw.bed" "shared.technical.raw.bed|linear_specific.technical.raw.bed" "pangenome_rescued.technical.raw.bed|linear_specific.technical.raw.bed"; do
    a="${pair%%|*}"; b="${pair#*|}"
    n="$(bedtools intersect -a "$d/$a" -b "$d/$b" -u | awk 'END{print NR+0}')"
    [[ "$n" -eq 0 ]] || { echo "ERROR non-disjoint family partitions: $a $b n=$n" >&2; exit 32; }
done

printf 'region\tstage\tintervals\tbp\n' > "$d/region_waterfall.tsv"
for spec in \
    "linear_family|technical|$d/linear_family.technical.bed" \
    "graph_family|technical|$d/graph_family.technical.bed" \
    "shared|technical_raw|$d/shared.technical.raw.bed" \
    "pangenome_rescued|technical_raw|$d/pangenome_rescued.technical.raw.bed" \
    "linear_specific|technical_raw|$d/linear_specific.technical.raw.bed" \
    "shared|somatic_eligible|$d/shared.somatic_eligible.bed" \
    "pangenome_rescued|somatic_eligible|$d/pangenome_rescued.somatic_eligible.bed" \
    "linear_specific|somatic_eligible|$d/linear_specific.somatic_eligible.bed"
do
    label="${spec%%|*}"; rest="${spec#*|}"; stage="${rest%%|*}"; file="${rest#*|}"
    printf '%s\t%s\t%s\t%s\n' "$label" "$stage" "$(bed_n "$file")" "$(bed_bp "$file")" >> "$d/region_waterfall.tsv"
done

printf 'region\tcopy_state\toverlap_bp\n' > "$d/copy_state_coverage.tsv"
for label in shared pangenome_rescued linear_specific; do
    file="$d/$label.somatic_eligible.bed"; total="$(bed_bp "$file")"
    tmp="$d/.$label.copy_state.tmp.$$"
    bedtools intersect -a "$file" -b "$OUT/00_preflight/normalized_resources/copy_state.bed" -wo |
        awk -F '\t' -v r="$label" 'BEGIN{OFS="\t"}{bp[$7]+=$8}END{for(s in bp)print r,s,bp[s]}' | sort -k2,2 > "$tmp"
    annotated="$(awk -F '\t' '{n+=$3}END{print n+0}' "$tmp")"
    cat "$tmp" >> "$d/copy_state_coverage.tsv"
    printf '%s\t%s\t%s\n' "$label" UNASSESSED "$((total-annotated))" >> "$d/copy_state_coverage.tsv"
    rm -f "$tmp"
done

printf 'region\tstratum\toverlap_bp\n' > "$d/context_coverage.tsv"
for label in shared pangenome_rescued linear_specific; do
    file="$d/$label.somatic_eligible.bed"
    for stratum in smaht_easy smaht_difficult smaht_extreme; do
        bp="$(bedtools intersect -a "$file" -b "$OUT/00_preflight/normalized_resources/$stratum.bed" | bedtools sort -i - | bedtools merge -i - | awk '{n+=$3-$2}END{print n+0}')"
        printf '%s\t%s\t%s\n' "$label" "$stratum" "$bp" >> "$d/context_coverage.tsv"
    done
done

for label in shared pangenome_rescued linear_specific; do
    n="$(bedtools intersect -a "$d/$label.somatic_eligible.bed" -b "$d/negative_exclusions.union.bed" -u | awk 'END{print NR+0}')"
    [[ "$n" -eq 0 ]] || { echo "ERROR negative-exclusion invariant: $label n=$n" >&2; exit 32; }
done

printf 'metric\tvalue\nlinear_partition_bp_delta\t0\ngraph_partition_bp_delta\t0\nfamily_partitions_pairwise_overlap_intervals\t0\neligible_overlap_negative_exclusions\t0\ncopy_state_role\tANNOTATION_ONLY\n' > "$d/invariants.tsv"
sha256sum "$d"/*.bed "$d"/*.tsv > "$d/outputs.sha256"; timestamp > "$d/completed.txt"
echo "ASSEMBLE=PASS linear8=8 graph8=8 shared_bp=$(bed_bp "$d/shared.somatic_eligible.bed")"
