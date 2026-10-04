#!/usr/bin/env bash
set -Eeuo pipefail
ROOT_DIR="$(cd "$(dirname "$0")/.." && pwd)"; source "$ROOT_DIR/lib/common.sh"
chr="$(chr_from_task)"; d="$(stage_dir 01 depth)/$chr"; mkdir -p "$d"
bins="$d/${chr}.${BIN_SIZE}bp.bed"
"$ROOT_DIR/scripts/make_bins.py" --fai "${GRCH38_FASTA}.fai" --size "$BIN_SIZE" --chrom "$chr" --out "$bins"
for sample in LCL5 LCL7 LCL8; do
  case "$sample" in LCL5) p="$LCL5_BAM_PATTERN";; LCL7) p="$LCL7_BAM_PATTERN";; LCL8) p="$LCL8_BAM_PATTERN";; esac
  bam="$(subst_chr "$p" "$chr")"; need_file "$bam"
  "$MOSDEPTH" -n --fast-mode --mapq "$MIN_MAPQ" --threads 4 --by "$bins" "$d/$sample" "$bam"
done
python3 "$ROOT_DIR/scripts/combine_depth.py" --chrom "$chr" --lcl5 "$d/LCL5.regions.bed.gz" --lcl7 "$d/LCL7.regions.bed.gz" --lcl8 "$d/LCL8.regions.bed.gz" --out "$d/${chr}.depth.tsv.gz"
date -Is > "$d/completed.txt"; echo "PASS depth $chr"
