#!/usr/bin/env bash
set -Eeuo pipefail
ROOT_DIR="$(cd "$(dirname "$0")/.." && pwd)"; source "$ROOT_DIR/lib/common.sh"
d="$(stage_dir 03 segmentation)"; mkdir -p "$d"
depth_raw="$d/LCL5.depth.raw.tsv.gz"; depth="$d/LCL5.depth.all.tsv.gz"; baf="$d/LCL5.baf.all.tsv.gz"
{ zcat "$(stage_dir 01 depth)/chr1/chr1.depth.tsv.gz" | head -n1; for chr in "${CHRS[@]}"; do zcat "$(stage_dir 01 depth)/$chr/$chr.depth.tsv.gz" | tail -n+2; done; } | gzip -c > "$depth_raw"
python3 "$ROOT_DIR/scripts/normalize_depth.py" --input "$depth_raw" --out "$depth"
{ zcat "$(stage_dir 02 baf)/chr1/chr1.baf.tsv.gz" | head -n1; for chr in "${CHRS[@]}"; do zcat "$(stage_dir 02 baf)/$chr/$chr.baf.tsv.gz" | tail -n+2; done; } | gzip -c > "$baf"
"$RSCRIPT" "$ROOT_DIR/scripts/segment_cbs.R" "$depth" "$baf" "$d/LCL5"
python3 "$ROOT_DIR/scripts/merge_segments.py" --depth "$depth" --baf "$baf" --depth-seg "$d/LCL5.depth.cbs.tsv" --baf-seg "$d/LCL5.baf.cbs.tsv" --out "$d/LCL5.copy_state_segments.GRCh38.tsv" --min-bins "$MIN_SEGMENT_BINS" --min-hets "$MIN_SEGMENT_HETS" --diploid "$DIPLOID_LOG2_MAX" --gain "$GAIN_LOG2_MIN" --loss "$LOSS_LOG2_MAX" --loh "$LOH_BAF_DEV_MIN"
mark_done "$d"; echo PASS
