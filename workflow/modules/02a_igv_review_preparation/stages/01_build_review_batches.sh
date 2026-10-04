#!/usr/bin/env bash
set -Eeuo pipefail
PACKAGE_ROOT=$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd); export PACKAGE_ROOT
source "$PACKAGE_ROOT/config/project.env"
[[ -s "$WORK_ROOT/00_preflight/completed.txt" ]] || { echo "ERROR: run stage 00 first" >&2; exit 1; }
OUT="$WORK_ROOT/01_batches"; [[ ! -e "$OUT" ]] || { echo "ERROR: immutable output exists: $OUT" >&2; exit 1; }
mkdir -p "$OUT"
"$PYTHON" "$PACKAGE_ROOT/scripts/build_igv_batches.py" --tracks "$WORK_ROOT/00_preflight/formal_tracks.tsv" --review-template "$REVIEW_TEMPLATE" --out "$OUT" --fasta "$FASTA" --window "$WINDOW_BP" --batch-size "$LOCI_PER_BATCH" --max-panel-height "$MAX_PANEL_HEIGHT" --expected-loci "$EXPECTED_LOCI"
awk -F '\t' -v e="$EXPECTED_TRACKS_PER_BATCH" 'NR>1 && $4!=e{bad++} END{exit bad?1:0}' "$OUT/batch_manifest.tsv"
[[ $(($(wc -l < "$OUT/LCL5.IGV.review_master.tsv")-1)) -eq "$EXPECTED_LOCI" ]]
python3 - "$OUT/LCL5.IGV.review_master.tsv" <<'PY'
import csv, sys
forbidden = {"truth_tier", "primary_family_state", "negative_confidence_subclass",
             "review_queue", "review_priority"}
with open(sys.argv[1], newline="", encoding="utf-8") as handle:
    fields = set(next(csv.reader(handle, delimiter="\t")))
leaked = sorted(fields & forbidden)
if leaked:
    raise SystemExit("reviewer-facing metadata leak: " + ",".join(leaked))
print("IGV_BLINDING_GATE=PASS")
PY
find "$OUT" -type f ! -name outputs.sha256 ! -name completed.txt -print0 | sort -z | xargs -0 sha256sum > "$OUT/outputs.sha256"
date -Is > "$OUT/completed.txt"
