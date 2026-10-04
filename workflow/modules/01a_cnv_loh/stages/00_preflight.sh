#!/usr/bin/env bash
set -Eeuo pipefail
ROOT_DIR="$(cd "$(dirname "$0")/.." && pwd)"; source "$ROOT_DIR/lib/common.sh"
d="$(stage_dir 00 preflight)"; mkdir -p "$d"
exec > >(tee "$d/preflight.tsv") 2> >(tee "$d/preflight.err" >&2)
printf 'check\tstatus\tdetail\n'
fail=0
for cmd in "$SAMTOOLS" "$BCFTOOLS" "$MOSDEPTH" "$BEDTOOLS" "$RSCRIPT"; do
  if command -v "$cmd" >/dev/null 2>&1 || [[ -x "$cmd" ]]; then printf 'command\tPASS\t%s\n' "$cmd"; else printf 'command\tFAIL\t%s\n' "$cmd"; fail=1; fi
done
for f in "$GRCH38_FASTA" "${GRCH38_FASTA}.fai"; do
  if [[ -s "$f" ]]; then printf 'reference\tPASS\t%s\n' "$f"; else printf 'reference\tFAIL\t%s\n' "$f"; fail=1; fi
done
for chr in "${CHRS[@]}"; do
  for sample in LCL5 LCL7 LCL8; do
    case "$sample" in LCL5) p="$LCL5_BAM_PATTERN";; LCL7) p="$LCL7_BAM_PATTERN";; LCL8) p="$LCL8_BAM_PATTERN";; esac
    bam="$(subst_chr "$p" "$chr")"
    if [[ -s "$bam" ]] && [[ -s "${bam}.bai" || -s "${bam%.bam}.bai" ]]; then
      if "$SAMTOOLS" quickcheck "$bam" 2>/dev/null; then printf 'bam_%s_%s\tPASS\t%s\n' "$sample" "$chr" "$bam"; else printf 'bam_%s_%s\tFAIL\tquickcheck:%s\n' "$sample" "$chr" "$bam"; fail=1; fi
    else printf 'bam_%s_%s\tFAIL\tmissing_bam_or_index:%s\n' "$sample" "$chr" "$bam"; fail=1; fi
  done
done
if [[ "$LCL5_GERMLINE_VCF" == AUTO || ! -s "$LCL5_GERMLINE_VCF" ]]; then
  printf 'germline_vcf\tACTION_REQUIRED\tSet LCL5_GERMLINE_VCF in config/project.env\n'; fail=1
fi
if [[ "$HIGH_CONF_BED" == AUTO || ! -s "$HIGH_CONF_BED" ]]; then
  printf 'high_conf_bed\tACTION_REQUIRED\tSet HIGH_CONF_BED in config/project.env\n'; fail=1
fi
if command -v "$RSCRIPT" >/dev/null 2>&1 && "$RSCRIPT" -e 'quit(status=ifelse(requireNamespace("DNAcopy",quietly=TRUE),0,1))' >/dev/null 2>&1; then
  printf 'R_DNAcopy\tPASS\tinstalled\n'
else printf 'R_DNAcopy\tFAIL\tinstall Bioconductor DNAcopy\n'; fail=1; fi
printf 'policy\tPASS\tLCL7/LCL8 are QC backgrounds, not matched-normal genotypes\n'
printf 'coordinate_system\tPASS\tlinear_GRCh38_no_alt\n'
(( fail==0 )) || die 'preflight failed; resolve FAIL/ACTION_REQUIRED rows'
mark_done "$d"; echo PASS
