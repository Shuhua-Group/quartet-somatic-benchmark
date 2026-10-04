#!/usr/bin/env bash

run_ngs_caller() {
    local prefix="${OUTPUT_VCF%.vcf.gz}"
    local contamination=${NGS_CONTAMINATION_PATTERN//\{CHR\}/$CHROM}
    command -v "$GATK_CALL" >/dev/null 2>&1 || {
        echo "ERROR GATK executable unavailable: $GATK_CALL" >&2
        return 90
    }
    local required
    for required in "$GRCH38_PON" "$GRCH38_GERMLINE" "$contamination"; do
        [[ -s "$required" ]] || { echo "ERROR missing frozen Mutect2 input: $required" >&2; return 90; }
    done
    "$GATK_CALL" --java-options '-Xmx32G -XX:ParallelGCThreads=4' Mutect2 \
        -R "$REFERENCE_FASTA" -I "$TUMOR_BAM" -tumor LCL5 \
        -I "$NORMAL_BAM" -normal Parents -pon "$GRCH38_PON" \
        --germline-resource "$GRCH38_GERMLINE" -L "$TARGET_BED" \
        --af-of-alleles-not-in-resource 0.000001 \
        --f1r2-tar-gz "${prefix}.f1r2.tar.gz" -O "${prefix}.Mutect2.vcf.gz"
    "$GATK_CALL" --java-options '-Xmx32G' LearnReadOrientationModel \
        -I "${prefix}.f1r2.tar.gz" -O "${prefix}.read-orientation-model.tar.gz"
    "$GATK_CALL" --java-options '-Xmx32G' FilterMutectCalls \
        -R "$REFERENCE_FASTA" -V "${prefix}.Mutect2.vcf.gz" \
        --contamination-table "$contamination" -L "$TARGET_BED" \
        --ob-priors "${prefix}.read-orientation-model.tar.gz" \
        -O "${prefix}.filtered.vcf.gz"
    "$BCFTOOLS" view -f PASS "${prefix}.filtered.vcf.gz" -Oz -o "$OUTPUT_VCF"
}

run_hifi_caller() {
    local out_dir
    out_dir=$(dirname "$OUTPUT_VCF")
    command -v "$SINGULARITY_EXEC" >/dev/null 2>&1 || {
        echo "ERROR Singularity executable unavailable: $SINGULARITY_EXEC" >&2
        return 90
    }
    mkdir -p "$out_dir/logs" "$out_dir/intermediate_results_dir"
    export TMPDIR="$out_dir/intermediate_results_dir"

    # Bind all required host directories explicitly. This avoids relying on a
    # site-specific default policy and keeps both output and TMP writable.
    local bind_csv
    bind_csv=$(printf '%s\n' \
        "$out_dir" "$(dirname "$REFERENCE_FASTA")" \
        "$(dirname "$TUMOR_BAM")" "$(dirname "$NORMAL_BAM")" |
        awk 'NF&&!seen[$0]++{printf "%s%s:%s",sep,$0,$0;sep=","}')

    "$SINGULARITY_EXEC" exec --bind "$bind_csv" "$DEEPSOMATIC_IMAGE" run_deepsomatic \
        --model_type=PACBIO \
        --ref="$REFERENCE_FASTA" \
        --reads_tumor="$TUMOR_BAM" \
        --reads_normal="$NORMAL_BAM" \
        --output_vcf="$OUTPUT_VCF" \
        --sample_name_tumor=LCL5 \
        --sample_name_normal=Parents \
        --num_shards="$THREADS" \
        --logging_dir="$out_dir/logs" \
        --intermediate_results_dir="$out_dir/intermediate_results_dir" \
        --use_default_pon_filtering=true \
        --regions="$TARGET_BED"
}
