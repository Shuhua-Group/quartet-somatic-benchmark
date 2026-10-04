#!/usr/bin/env bash
set -Eeuo pipefail
source "$CONFIG"
source "$PACKAGE_ROOT/config/caller_hooks.sh"
task_id=${1:?task_id required}
manifest="$OUT_ROOT/lod/lod_tasks.tsv"
[[ -s "$OUT_ROOT/lod/PREPARATION_COMPLETE.txt" && -s "$manifest" ]] || { echo "ERROR run prepare first" >&2; exit 3; }
row=$(awk -F'\t' -v id="$task_id" 'NR>1&&$1==id{print; n++} END{if(n!=1)exit 2}' "$manifest") || { echo "ERROR task_id not unique: $task_id" >&2; exit 3; }
IFS=$'\t' read -r _ platform target seed chrom <<< "$row"
fraction=$(awk -F'\t' -v p="$platform" -v t="$target" '$1==p&&$3==t{print $4}' "$OUT_ROOT/lod/downsample_plan.tsv")
[[ -n "$fraction" ]] || { echo "ERROR no fraction" >&2; exit 3; }

if [[ "$platform" == NGS ]]; then
    tumor=${LCL5_NGS_BAM_PATTERN//\{CHR\}/$chrom}
    normal=${PARENTS_NGS_BAM_PATTERN//\{CHR\}/$chrom}
else
    tumor=$LCL5_HIFI_BAM
    normal=$PARENTS_HIFI_BAM
fi
for input in "$tumor" "$normal" "$GRCH38_FASTA"; do [[ -s "$input" ]] || { echo "ERROR missing input: $input" >&2; exit 3; }; done
$SAMTOOLS quickcheck -v "$tumor" "$normal"
$SAMTOOLS idxstats "$tumor" >/dev/null
$SAMTOOLS idxstats "$normal" >/dev/null

out="$OUT_ROOT/lod/query/${platform}/${target}x/seed${seed}/${chrom}"
mkdir -p "$out"
[[ ! -s "$out/completed.txt" ]] || { echo "SKIP completed task_id=$task_id"; exit 0; }
bed="$out/target.bed"
awk -v c="$chrom" '$1==c' "$TARGET_BED" > "$bed"
[[ -s "$bed" ]] || { echo "ERROR no target intervals for $chrom" >&2; exit 3; }

tbam="$out/LCL5.${platform}.${target}x.seed${seed}.${chrom}.bam"
tmpbam="${tbam}.tmp.$$"
if [[ "$target" == FULL ]]; then
    $SAMTOOLS view -@ "$TASK_THREADS" -b -L "$bed" "$tumor" | $SAMTOOLS sort -@ "$TASK_THREADS" -o "$tmpbam" -
else
    digits=${fraction#0.}; sample_arg="${seed}.${digits}"
    $SAMTOOLS view -@ "$TASK_THREADS" -b -s "$sample_arg" -L "$bed" "$tumor" | $SAMTOOLS sort -@ "$TASK_THREADS" -o "$tmpbam" -
fi
mv "$tmpbam" "$tbam"
$SAMTOOLS index -@ "$TASK_THREADS" "$tbam"

export PLATFORM="$platform" TARGET_DEPTH="$target" SEED="$seed" CHROM="$chrom"
export TUMOR_BAM="$tbam" NORMAL_BAM="$normal" TARGET_BED="$bed"
export REFERENCE_FASTA="$GRCH38_FASTA" OUTPUT_VCF="$out/query.vcf.gz" THREADS="$TASK_THREADS"
{
    echo "task_id=$task_id"
    echo "platform=$platform"
    echo "target_depth=$target"
    echo "seed=$seed"
    echo "chrom=$chrom"
    echo "fraction=$fraction"
    echo "tumor_source=$tumor"
    echo "normal_source=$normal"
    echo "target_bed=$bed"
    echo "output_vcf=$OUTPUT_VCF"
} > "$out/task_contract.txt"

[[ "$platform" == NGS ]] && run_ngs_caller || run_hifi_caller
[[ -s "$OUTPUT_VCF" ]] || { echo "ERROR caller output missing" >&2; exit 5; }
$BCFTOOLS index -f -t "$OUTPUT_VCF"

$SAMTOOLS depth -a -d 0 -q 20 -Q 20 -G 0xF04 -b "$bed" "$tbam" | awk '{s+=$3;n++} END{print "positions\tmean_depth"; print n"\t"(n?s/n:0)}' > "$out/achieved_depth.tsv"
$BCFTOOLS query -f '%CHROM\t%POS0\t%END\n' "$OUTPUT_VCF" | awk 'BEGIN{OFS="\t"} $3=="."{$3=$2+1} {print}' > "$out/query.calls.bed"
outside=0
if [[ -s "$out/query.calls.bed" ]]; then outside=$($BEDTOOLS intersect -a "$out/query.calls.bed" -b "$bed" -v | wc -l); fi
printf 'metric\tvalue\nregion_outside_calls\t%s\n' "$outside" > "$out/region_confinement.tsv"
[[ "$outside" -eq 0 ]] || { echo "ERROR calls outside target BED: $outside" >&2; exit 6; }

$BCFTOOLS query -l "$OUTPUT_VCF" > "$out/vcf.samples.txt"
sample_signature=$(paste -sd, "$out/vcf.samples.txt")
if [[ "$platform" == NGS ]]; then expected_signature="LCL5,Parents"; else expected_signature="LCL5"; fi
[[ "$sample_signature" == "$expected_signature" ]] || {
    echo "ERROR sample contract: platform=$platform expected=$expected_signature observed=$sample_signature" >&2
    exit 6
}
(cd "$out" && sha256sum target.bed "$(basename "$tbam")" "$(basename "$tbam.bai")" \
    "$(basename "$OUTPUT_VCF")" "$(basename "$OUTPUT_VCF.tbi")" task_contract.txt achieved_depth.tsv region_confinement.tsv > outputs.sha256)
date -Is > "$out/completed.txt"
echo "PASS task_id=$task_id platform=$platform depth=$target seed=$seed chrom=$chrom"
