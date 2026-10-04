#!/usr/bin/env bash
set -Eeuo pipefail
source "$CONFIG"
mkdir -p "$OUT_ROOT/lod/depth" "$OUT_ROOT/lod/logs" "$OUT_ROOT/lod/status"
for tool in "$SAMTOOLS" "$BCFTOOLS" "$BEDTOOLS" "$GATK_CALL" "$SINGULARITY_EXEC" cmp sha256sum; do command -v "$tool" >/dev/null 2>&1 || { echo "ERROR tool unavailable: $tool" >&2; exit 2; }; done
[[ -s "$GRCH38_FASTA" && -s "${GRCH38_FASTA}.fai" ]] || { echo "ERROR reference or fai missing" >&2; exit 2; }
[[ -s "$DEEPSOMATIC_IMAGE" ]] || { echo "ERROR DeepSomatic image missing: $DEEPSOMATIC_IMAGE" >&2; exit 2; }
[[ "$DEEPSOMATIC_IMAGE_SHA256" =~ ^[0-9a-f]{64}$ ]] || { echo "ERROR invalid DEEPSOMATIC_IMAGE_SHA256" >&2; exit 2; }
observed_image_sha=$(sha256sum "$DEEPSOMATIC_IMAGE" | awk '{print $1}')
[[ "$observed_image_sha" == "$DEEPSOMATIC_IMAGE_SHA256" ]] || { echo "ERROR DeepSomatic image checksum mismatch" >&2; exit 2; }

[[ -s "$LOD_SITES" ]] || { echo "ERROR missing frozen LOD sites: $LOD_SITES" >&2; exit 3; }
mkdir -p "$(dirname "$TARGET_BED")"
tmp_bed="${TARGET_BED}.tmp.$$"
tmp_sites="${TARGET_BED}.sites.tsv.tmp.$$"
trap 'rm -f "$tmp_bed" "$tmp_sites"' EXIT
python3 "$PACKAGE_ROOT/scripts/build_targets.py" \
    --sites "$LOD_SITES" --fai "${GRCH38_FASTA}.fai" \
    --padding "$TARGET_PADDING_BP" --expected-sites "$EXPECTED_REVIEW_LOCI" \
    --expected-intervals "$EXPECTED_MERGED_INTERVALS" \
    --output-bed "$tmp_bed" --output-sites "$tmp_sites"
if [[ -s "$TARGET_BED" ]] && ! cmp -s "$tmp_bed" "$TARGET_BED"; then
    echo "ERROR existing TARGET_BED differs from deterministic rebuild: $TARGET_BED" >&2
    exit 3
fi
if [[ -s "${TARGET_BED}.sites.tsv" ]] && ! cmp -s "$tmp_sites" "${TARGET_BED}.sites.tsv"; then
    echo "ERROR existing target sites differ from deterministic rebuild: ${TARGET_BED}.sites.tsv" >&2
    exit 3
fi
mv "$tmp_bed" "$TARGET_BED"
mv "$tmp_sites" "${TARGET_BED}.sites.tsv"
trap - EXIT
[[ -s "$TARGET_BED" ]] || { echo "ERROR target BED build failed: $TARGET_BED" >&2; exit 3; }
awk 'BEGIN{OFS="\t"} NF<3 || $2!~/^[0-9]+$/ || $3!~/^[0-9]+$/ || $2<0 || $3<=$2{bad++} END{exit bad?1:0}' "$TARGET_BED" || { echo "ERROR invalid BED" >&2; exit 3; }
LC_ALL=C sort -c -k1,1V -k2,2n -k3,3n "$TARGET_BED" || { echo "ERROR target BED not canonically sorted" >&2; exit 3; }
overlap=$($BEDTOOLS merge -i "$TARGET_BED" | wc -l)
raw=$(wc -l < "$TARGET_BED")
[[ "$overlap" -eq "$raw" ]] || { echo "ERROR target BED contains overlapping/mergeable intervals: raw=$raw merged=$overlap" >&2; exit 3; }
[[ "$raw" -eq "$EXPECTED_MERGED_INTERVALS" ]] || { echo "ERROR intervals=$raw expected=$EXPECTED_MERGED_INTERVALS" >&2; exit 3; }
sites_file="${TARGET_BED}.sites.tsv"
if [[ -s "$sites_file" ]]; then
    sites=$(($(wc -l < "$sites_file")-1))
    [[ "$sites" -eq "$EXPECTED_REVIEW_LOCI" ]] || { echo "ERROR review sites=$sites expected=$EXPECTED_REVIEW_LOCI" >&2; exit 3; }
fi

printf 'platform\tfull_mean_depth\ttarget_depth\tfraction\n' > "$OUT_ROOT/lod/downsample_plan.tsv.tmp"
for platform in NGS HIFI; do
    if [[ "$platform" == NGS ]]; then
        depths=$LOD_NGS_DEPTHS
        mean=$(for chrom in $LOD_CHROMS; do
            bam=${LCL5_NGS_BAM_PATTERN//\{CHR\}/$chrom}
            [[ -s "$bam" ]] || { echo "ERROR missing $bam" >&2; exit 3; }
            bed="$OUT_ROOT/lod/depth/${chrom}.bed"
            awk -v c="$chrom" '$1==c' "$TARGET_BED" > "$bed"
            [[ -s "$bed" ]] && $SAMTOOLS depth -a -d 0 -q 20 -Q 20 -G 0xF04 -b "$bed" "$bam"
        done | awk '{s+=$3;n++} END{if(!n)exit 2;printf "%.6f",s/n}')
    else
        depths=$LOD_HIFI_DEPTHS
        [[ -s "$LCL5_HIFI_BAM" ]] || { echo "ERROR missing $LCL5_HIFI_BAM" >&2; exit 3; }
        mean=$($SAMTOOLS depth -a -d 0 -q 20 -Q 20 -G 0xF04 -b "$TARGET_BED" "$LCL5_HIFI_BAM" | awk '{s+=$3;n++} END{if(!n)exit 2;printf "%.6f",s/n}')
    fi
    printf '%s\t%s\n' "$platform" "$mean" > "$OUT_ROOT/lod/depth/${platform}.full_mean.tsv"
    for target in $depths; do
        if [[ "$target" == FULL ]]; then fraction=1.000000
        else
            fraction=$(awk -v t="$target" -v m="$mean" 'BEGIN{f=t/m;if(f<=0||f>=1)exit 2;printf "%.9f",f}') || { echo "ERROR target ${target}x invalid for mean ${mean}x" >&2; exit 4; }
        fi
        printf '%s\t%s\t%s\t%s\n' "$platform" "$mean" "$target" "$fraction" >> "$OUT_ROOT/lod/downsample_plan.tsv.tmp"
    done
done
mv "$OUT_ROOT/lod/downsample_plan.tsv.tmp" "$OUT_ROOT/lod/downsample_plan.tsv"

manifest="$OUT_ROOT/lod/lod_tasks.tsv"
printf 'task_id\tplatform\ttarget_depth\tseed\tchrom\n' > "$manifest.tmp"
task=0
for platform in NGS HIFI; do
    [[ "$platform" == NGS ]] && depths=$LOD_NGS_DEPTHS || depths=$LOD_HIFI_DEPTHS
    for depth in $depths; do
        [[ "$depth" == FULL ]] && seeds=0 || seeds=$LOD_SEEDS
        for seed in $seeds; do
            for chrom in $LOD_CHROMS; do
                task=$((task+1))
                printf '%d\t%s\t%s\t%s\t%s\n' "$task" "$platform" "$depth" "$seed" "$chrom" >> "$manifest.tmp"
            done
        done
    done
done
mv "$manifest.tmp" "$manifest"

[[ "$task" -eq "$EXPECTED_TASKS" ]] || { echo "ERROR tasks=$task expected=$EXPECTED_TASKS" >&2; exit 5; }
duplicates=$(tail -n +2 "$manifest" | cut -f2-5 | sort | uniq -d | wc -l)
[[ "$duplicates" -eq 0 ]] || { echo "ERROR duplicate task tuples=$duplicates" >&2; exit 5; }
awk -F'\t' 'NR>1 && (($3=="FULL"&&$4!=0)||($3!="FULL"&&$4==0)){bad++} END{exit bad?1:0}' "$manifest" || { echo "ERROR FULL/seed contract" >&2; exit 5; }

tool_versions="$OUT_ROOT/lod/tool_versions.tsv"
printf 'tool\tresolved_path\tversion\n' > "$tool_versions"
for spec in \
    "samtools|$SAMTOOLS|--version" \
    "bcftools|$BCFTOOLS|--version" \
    "bedtools|$BEDTOOLS|--version" \
    "gatk|$GATK_CALL|--version" \
    "singularity|$SINGULARITY_EXEC|--version"
do
    IFS='|' read -r label command version_arg <<< "$spec"
    resolved=$(command -v "$command")
    version=$($command "$version_arg" 2>&1 | head -1 || true)
    version=${version//$'\t'/ }
    printf '%s\t%s\t%s\n' "$label" "$resolved" "$version" >> "$tool_versions"
done

checksum_inputs=("$TARGET_BED" "$OUT_ROOT/lod/downsample_plan.tsv" "$manifest" "$tool_versions" "$DEEPSOMATIC_IMAGE")
[[ -s "$sites_file" ]] && checksum_inputs+=("$sites_file")
sha256sum "${checksum_inputs[@]}" > "$OUT_ROOT/lod/preparation.sha256"
date -Is > "$OUT_ROOT/lod/PREPARATION_COMPLETE.txt"
printf 'PASS intervals=%d tasks=%d\n' "$raw" "$task"
