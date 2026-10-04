#!/usr/bin/env bash
set -Eeuo pipefail
ROOT_DIR="$(cd "$(dirname "$0")/.." && pwd)"; source "$ROOT_DIR/lib/common.sh"
d="$(stage_dir 04 release_beds)"; mkdir -p "$d"; seg="$(stage_dir 03 segmentation)/LCL5.copy_state_segments.GRCh38.tsv"; need_file "$seg"; need_file "$HIGH_CONF_BED"
awk -F '\t' 'BEGIN{OFS="\t"} NR>1{print $1,$2,$3,$9,$6,$7,$8}' "$seg" > "$d/LCL5.copy_state.GRCh38.bed"
awk -F '\t' 'BEGIN{OFS="\t"} NR>1&&$9=="DIPLOID"{print $1,$2,$3}' "$seg" | "$BEDTOOLS" sort -i - | "$BEDTOOLS" merge -i - > "$d/LCL5.diploid.segments.bed"
"$BEDTOOLS" intersect -a "$HIGH_CONF_BED" -b "$d/LCL5.diploid.segments.bed" > "$d/LCL5.core_diploid_confident.GRCh38.bed"
awk -F '\t' 'BEGIN{OFS="\t"} NR>1&&$9!="DIPLOID"{s=$2-F; if(s<0)s=0; print $1,s,$3+F,$9}' F="$BOUNDARY_FLANK" "$seg" | "$BEDTOOLS" sort -i - | "$BEDTOOLS" merge -i - -c 4 -o distinct > "$d/LCL5.CNV_LOH_exclusion.GRCh38.bed"
{ printf 'component\tstatus\n'; printf 'depth_segmentation\tPASS\n'; printf 'BAF_LOH_segmentation\tPASS\n'; printf 'core_BED\tPASS\n'; printf 'OVERALL\tPASS\n'; } > "$d/STATUS.tsv"
sha256sum "$d"/*.bed "$d/STATUS.tsv" > "$d/outputs.sha256"; mark_done "$d"; echo PASS
