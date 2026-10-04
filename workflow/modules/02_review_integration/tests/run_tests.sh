#!/usr/bin/env bash
set -Eeuo pipefail
ROOT=$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)
T=$(mktemp -d); trap 'rm -rf "$T"' EXIT
header=$'variant_id\tchrom\tpos\tref\talt\tdecision\treason\treviewer_code\treview_date\trules_version'
printf '%s\n' "$header" > "$T/a.tsv"; printf '%s\n' "$header" > "$T/b.tsv"
printf 'variant_id\tchrom\tpos\tref\talt\treview_queue\n' > "$T/key.tsv"
for i in 10 20 30 40; do
  vid="chr1:${i}:A:C"
  printf '%s\tchr1\t%s\tA\tC\tPASS\tclean\tA\t2026-08-30\tv1\n' "$vid" "$i" >> "$T/a.tsv"
  decision=PASS; reason=clean
  [[ "$i" -eq 40 ]] && { decision=HOLD; reason=ambiguous; }
  printf '%s\tchr1\t%s\tA\tC\t%s\t%s\tB\t2026-08-30\tv1\n' "$vid" "$i" "$decision" "$reason" >> "$T/b.tsv"
  printf '%s\tchr1\t%s\tA\tC\tPRIMARY_REFERENCE_ROBUST\n' "$vid" "$i" >> "$T/key.tsv"
done
python3 "$ROOT/scripts/00_build_dual_review_comparison.py" \
  --reviewer-a "$T/a.tsv" --reviewer-b "$T/b.tsv" --provenance-key "$T/key.tsv" \
  --output "$T/comparison.tsv" --expected-loci 4 --expected-conflicts 1 >/dev/null
[[ $(($(wc -l < "$T/comparison.tsv") - 1)) -eq 4 ]]
[[ $(awk -F '\t' 'NR>1 && $11==0{n++} END{print n+0}' "$T/comparison.tsv") -eq 1 ]]
echo REVIEW_INTEGRATION_TESTS=PASS
