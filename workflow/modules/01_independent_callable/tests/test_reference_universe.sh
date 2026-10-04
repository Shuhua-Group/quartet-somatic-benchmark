#!/usr/bin/env bash
set -Eeuo pipefail
HERE="$(cd "$(dirname "$0")/.." && pwd)"
t="$(mktemp -d)"; trap 'rm -rf "$t"' EXIT
printf '>chr1\nACGTNNAC\n>chr2\nNNGT\n' > "$t/ref.fa"
printf 'chr1\t8\t6\t8\t9\nchr2\t4\t21\t4\t5\n' > "$t/ref.fa.fai"
printf 'chr1\nchr2\n' > "$t/chroms"
python3 "$HERE/scripts/build_reference_universe.py" --fasta "$t/ref.fa" --fai "$t/ref.fa.fai" --chromosomes "$t/chroms" --expected-chromosomes 2 --outdir "$t/out" >/dev/null
printf 'chr1\t0\t4\nchr1\t6\t8\nchr2\t2\t4\n' > "$t/expected.bed"
cmp "$t/expected.bed" "$t/out/reference_primary_acgt_universe.bed"
awk -F '\t' '$1=="TOTAL"&&$2==12&&$3==8&&$4==4&&$5==3{ok=1}END{exit !ok}' "$t/out/reference_universe_contract.tsv"
echo "TEST_REFERENCE_UNIVERSE=PASS"
