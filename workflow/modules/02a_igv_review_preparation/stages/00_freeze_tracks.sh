#!/usr/bin/env bash
set -Eeuo pipefail
PACKAGE_ROOT=$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd); export PACKAGE_ROOT
source "$PACKAGE_ROOT/config/project.env"
OUT="$WORK_ROOT/00_preflight"; [[ ! -e "$OUT/completed.txt" ]] || { echo "SKIP: preflight complete"; exit 0; }
mkdir -p "$OUT"
for f in "$REVIEW_TEMPLATE" "$FASTA" "$TRACK_SOURCES"; do [[ -s "$f" ]] || { echo "ERROR: missing $f" >&2; exit 1; }; done
command -v "$SAMTOOLS" >/dev/null || { echo "ERROR: samtools unavailable" >&2; exit 1; }
"$PYTHON" "$PACKAGE_ROOT/scripts/freeze_tracks.py" --sources "$TRACK_SOURCES" --output "$OUT/formal_tracks.tsv"
grep -q '/LCL6_subBAM/' "$OUT/formal_tracks.tsv" && { echo "ERROR: historical mixed LCL6 path detected" >&2; exit 1; }
grep -q '/10_clean_linear/LCL6.clean.calling.bam' "$OUT/formal_tracks.tsv" || { echo "ERROR: clean linear LCL6 absent" >&2; exit 1; }
grep -q '/11_clean_graph/LCL6.chr1.clean.audit.bam' "$OUT/formal_tracks.tsv" || { echo "ERROR: clean graph LCL6 absent" >&2; exit 1; }
printf 'track_id\tchrom\tbam\tindex\tquickcheck\tstatus\n' > "$OUT/bam_audit.tsv"
tail -n +2 "$OUT/formal_tracks.tsv" | while IFS=$'\t' read -r id platform lane sample chrom bam provenance; do
  idx=MISSING; [[ -s "${bam}.bai" || -s "${bam%.bam}.bai" || -s "${bam}.csi" ]] && idx=PASS
  qc=FAIL; [[ -s "$bam" ]] && "$SAMTOOLS" quickcheck -v "$bam" >/dev/null 2>&1 && qc=PASS
  status=FAIL; [[ "$idx" == PASS && "$qc" == PASS ]] && status=PASS
  printf '%s\t%s\t%s\t%s\t%s\t%s\n' "$id" "$chrom" "$bam" "$idx" "$qc" "$status"
done >> "$OUT/bam_audit.tsv"
awk -F '\t' 'NR>1 && $6!="PASS"{bad++} END{exit bad?1:0}' "$OUT/bam_audit.tsv" || { echo "ERROR: BAM preflight failure; inspect $OUT/bam_audit.tsv" >&2; exit 1; }
cp "$PACKAGE_ROOT/config/project.env" "$OUT/project.env.snapshot"
cp "$TRACK_SOURCES" "$OUT/track_sources.snapshot.tsv"
sha256sum "$OUT/formal_tracks.tsv" "$OUT/bam_audit.tsv" "$OUT/project.env.snapshot" "$OUT/track_sources.snapshot.tsv" > "$OUT/outputs.sha256"
date -Is > "$OUT/completed.txt"
echo "PASS: 16-track source design frozen"
