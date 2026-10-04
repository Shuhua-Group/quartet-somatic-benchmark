#!/usr/bin/env bash
set -Eeuo pipefail
ROOT_DIR="$(cd "$(dirname "$0")/.." && pwd)"; source "$ROOT_DIR/lib/common.sh"
chr="$(chr_from_task)"; d="$(stage_dir 02 baf)/$chr"; mkdir -p "$d"
need_file "$LCL5_GERMLINE_VCF"; need_file "$HIGH_CONF_BED"
bam="$(subst_chr "$LCL5_BAM_PATTERN" "$chr")"; need_file "$bam"
markers="$d/${chr}.LCL5.het.vcf.gz"
sample=$($BCFTOOLS query -l "$LCL5_GERMLINE_VCF" | awk '$0=="LCL5"{print;exit}')
[[ "$sample" == LCL5 ]] || die 'LCL5 sample absent from germline VCF'
$BCFTOOLS view -r "$chr" -R "$HIGH_CONF_BED" -s LCL5 -m2 -M2 -v snps -i 'GT="het"' -Oz -o "$markers" "$LCL5_GERMLINE_VCF"
$BCFTOOLS index -f -t "$markers"
$BCFTOOLS mpileup -f "$GRCH38_FASTA" -R "$markers" -q "$MIN_MAPQ" -Q "$MIN_BASEQ" -a FORMAT/AD,FORMAT/DP -Ou "$bam" |
  $BCFTOOLS query -f '%CHROM\t%POS\t%REF\t%ALT[\t%AD\t%DP]\n' |
  python3 "$ROOT_DIR/scripts/format_baf.py" | gzip -c > "$d/${chr}.baf.tsv.gz"
date -Is > "$d/completed.txt"; echo "PASS baf $chr"
