#!/usr/bin/env bash
set -Eeuo pipefail
PACKAGE_ROOT=$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd); export PACKAGE_ROOT
source "$PACKAGE_ROOT/config/project.env"
[[ -s "$WORK_ROOT/01_batches/completed.txt" ]] || { echo "ERROR: run stage 01 first" >&2; exit 1; }
[[ -x "$IGV_BIN" ]] || { echo "ERROR: IGV unavailable: $IGV_BIN" >&2; exit 1; }
[[ -x "$XVFB_BIN" ]] || { echo "ERROR: Xvfb unavailable: $XVFB_BIN" >&2; exit 1; }
OUT="$WORK_ROOT/02_offline_render"; mkdir -p "$OUT/logs"
printf 'batch_id\tchrom\texpected_loci\tobserved_png\tn_tracks\tstatus\n' > "$OUT/render_status.tsv.tmp"
tail -n +2 "$WORK_ROOT/01_batches/batch_manifest.tsv" | while IFS=$'\t' read -r batch chrom loci tracks batch_file snapshot_dir; do
  [[ "$tracks" -eq "$EXPECTED_TRACKS_PER_BATCH" ]] || { echo "ERROR: $batch has $tracks tracks" >&2; exit 1; }
  mkdir -p "$snapshot_dir"
  observed=$(find "$snapshot_dir" -maxdepth 1 -type f -name '*.png' | wc -l)
  if [[ "$observed" -ne "$loci" ]]; then
    display=$((100 + RANDOM % 500)); "$XVFB_BIN" ":$display" -screen 0 "${IGV_WIDTH}x${IGV_HEIGHT}x24" >"$OUT/logs/$batch.xvfb.out" 2>"$OUT/logs/$batch.xvfb.err" & xvfb_pid=$!
    trap 'kill "$xvfb_pid" 2>/dev/null || true' EXIT; export DISPLAY=":$display"
    "$IGV_BIN" -b "$batch_file" >"$OUT/logs/$batch.igv.out" 2>"$OUT/logs/$batch.igv.err"
    kill "$xvfb_pid" 2>/dev/null || true; wait "$xvfb_pid" 2>/dev/null || true; trap - EXIT
    observed=$(find "$snapshot_dir" -maxdepth 1 -type f -name '*.png' | wc -l)
  fi
  status=FAIL; [[ "$observed" -eq "$loci" ]] && status=PASS
  printf '%s\t%s\t%s\t%s\t%s\t%s\n' "$batch" "$chrom" "$loci" "$observed" "$tracks" "$status" >> "$OUT/render_status.tsv.tmp"
done
mv "$OUT/render_status.tsv.tmp" "$OUT/render_status.tsv"
awk -F '\t' 'NR>1{s+=$4; if($6!="PASS")bad++} END{if(bad||s!='"$EXPECTED_LOCI"')exit 1}' "$OUT/render_status.tsv"
sha256sum "$OUT/render_status.tsv" > "$OUT/outputs.sha256"; date -Is > "$OUT/completed.txt"
echo "PASS: rendered $EXPECTED_LOCI loci with $EXPECTED_TRACKS_PER_BATCH tracks per locus"
