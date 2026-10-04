#!/usr/bin/env bash
set -Eeuo pipefail
ROOT_DIR="$(cd "$(dirname "$0")/.." && pwd)"; source "$ROOT_DIR/lib/common.sh"
for cmd in samtools bedtools python3 sha256sum awk sort; do need_cmd "$cmd"; done
RG_CONTRACT="$ROOT_DIR/config/lcl6_rg_contract.tsv"
for f in "$REFERENCE" "$FAI" "$DATASETS" "$CHROMS" "$ROOT_DIR/config/scientific_contract.tsv" "$RG_CONTRACT" "$CNV_LOH_EXCLUSION_BED" "$COPY_STATE_BED" "$SMAHT_EASY_BED" "$SMAHT_DIFFICULT_BED" "$SMAHT_EXTREME_BED"; do need_file "$f"; done

[[ "$(awk 'NR>1&&NF{n++}END{print n+0}' "$DATASETS")" -eq 16 ]] || { echo "ERROR dataset manifest must contain exactly 16 rows" >&2; exit 2; }
[[ "$(awk 'NF{n++}END{print n+0}' "$CHROMS")" -eq 23 ]] || { echo "ERROR chromosome manifest must contain exactly 23 rows" >&2; exit 2; }
[[ "$(awk -F '\t' 'NR>1{$4=="linear"?a++:($4=="graph"?b++:x++)}END{print a+0,b+0,x+0}' "$DATASETS")" == "8 8 0" ]] || { echo "ERROR lane contract is not 8 linear plus 8 graph" >&2; exit 2; }

d="$OUT/00_preflight"; mkdir -p "$d/normalized_resources"
python3 "$ROOT_DIR/scripts/audit_no_leakage.py" --root "$ROOT_DIR"
python3 "$ROOT_DIR/scripts/build_reference_universe.py" --fasta "$REFERENCE" --fai "$FAI" --chromosomes "$CHROMS" --outdir "$d"

for spec in \
    "cnv_loh_exclusion|$CNV_LOH_EXCLUSION_BED" \
    "smaht_easy|$SMAHT_EASY_BED" \
    "smaht_difficult|$SMAHT_DIFFICULT_BED" \
    "smaht_extreme|$SMAHT_EXTREME_BED"
do
    label="${spec%%|*}"; input="${spec#*|}"
    python3 "$ROOT_DIR/scripts/normalize_bed.py" --input "$input" --fai "$FAI" --chromosomes "$CHROMS" --label "$label" --output "$d/normalized_resources/$label.bed"
done
python3 "$ROOT_DIR/scripts/normalize_copy_state.py" --input "$COPY_STATE_BED" --fai "$FAI" --chromosomes "$CHROMS" --output "$d/normalized_resources/copy_state.bed"

cp "$ROOT_DIR/config/scientific_contract.tsv" "$d/scientific_contract.tsv"
printf 'resource\trole\tpath\tbytes\tsha256\n' > "$d/input_resources.tsv"
while IFS='|' read -r name role path; do
    printf '%s\t%s\t%s\t%s\t%s\n' "$name" "$role" "$path" "$(file_bytes "$path")" "$(sha256sum "$path" | awk '{print $1}')" >> "$d/input_resources.tsv"
done <<EOF
REFERENCE|POSITIVE_UNIVERSE_SOURCE_ONLY|$REFERENCE
FAI|COORDINATE_CONTRACT|$FAI
CNV_LOH_EXCLUSION_BED|NEGATIVE_EXCLUSION_ONLY|$CNV_LOH_EXCLUSION_BED
COPY_STATE_BED|ANNOTATION_ONLY|$COPY_STATE_BED
SMAHT_EASY_BED|CONTEXT_ANNOTATION_ONLY|$SMAHT_EASY_BED
SMAHT_DIFFICULT_BED|CONTEXT_ANNOTATION_ONLY|$SMAHT_DIFFICULT_BED
SMAHT_EXTREME_BED|NEGATIVE_EXCLUSION_ONLY|$SMAHT_EXTREME_BED
EOF

printf 'task_id\tdataset_id\tsample\tplatform\tlane\tchrom\tbam\n' > "$d/tasks.tsv"
printf 'dataset_id\tsample\tplatform\tlane\tchrom\tbam\tbytes\tquickcheck\tcontig\n' > "$d/resolved_bams.tsv"
task=0
while IFS=$'\t' read -r dataset sample platform lane mode template; do
    [[ "$dataset" == dataset_id || -z "$dataset" ]] && continue
    while read -r chrom; do
        task=$((task+1)); bam="$(resolve_bam "$dataset" "$chrom")"; need_file "$bam"
        samtools quickcheck -v "$bam" >/dev/null
        samtools idxstats "$bam" | awk -v c="$chrom" '$1==c{ok=1}END{exit !ok}' || { echo "ERROR contig $chrom absent: $bam" >&2; exit 3; }
        if [[ "$sample" == LCL6 && "$platform" == NGS ]]; then
            observed="$(samtools view -H "$bam" | awk -F '\t' '$1=="@RG"{id=sm="";for(i=2;i<=NF;i++){if($i~/^ID:/)id=substr($i,4);if($i~/^SM:/)sm=substr($i,4)};print id"\t"sm}' | sort -u)"
            expected="$(awk -F '\t' -v x="$lane" 'NR>1&&$1==x{print $2"\t"$3}' "$RG_CONTRACT" | sort -u)"
            expected_n="$(printf '%s\n' "$expected" | awk 'NF{n++}END{print n+0}')"
            [[ "$expected_n" -eq 3 ]] || { echo "ERROR invalid frozen LCL6 RG contract for lane=$lane" >&2; exit 3; }
            if [[ "$observed" != "$expected" ]]; then
                echo "ERROR clean LCL6 RG contract failed: $bam" >&2
                echo "OBSERVED:" >&2; printf '%s\n' "$observed" >&2
                echo "EXPECTED lane=$lane:" >&2; printf '%s\n' "$expected" >&2
                exit 3
            fi
        fi
        printf '%s\t%s\t%s\t%s\t%s\t%s\t%s\n' "$task" "$dataset" "$sample" "$platform" "$lane" "$chrom" "$bam" >> "$d/tasks.tsv"
        printf '%s\t%s\t%s\t%s\t%s\t%s\t%s\tPASS\tPASS\n' "$dataset" "$sample" "$platform" "$lane" "$chrom" "$bam" "$(file_bytes "$bam")" >> "$d/resolved_bams.tsv"
    done < "$CHROMS"
done < "$DATASETS"
[[ "$task" -eq 368 ]] || { echo "ERROR resolved task count $task, expected 368" >&2; exit 3; }

sha256sum "$d/scientific_contract.tsv" "$RG_CONTRACT" "$d/input_resources.tsv" "$d/resolved_bams.tsv" "$d/tasks.tsv" "$d/reference_primary_acgt_universe.bed" "$d/reference_universe_contract.tsv" "$d"/universe_by_chrom/*.bed "$d"/normalized_resources/*.bed > "$d/outputs.sha256"
timestamp > "$d/completed.txt"
echo "PREFLIGHT=PASS datasets=16 chromosomes=23 tasks=368 positive_universe=REFERENCE_ACGT_ONLY"
