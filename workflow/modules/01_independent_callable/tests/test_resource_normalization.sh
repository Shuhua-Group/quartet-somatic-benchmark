#!/usr/bin/env bash
set -Eeuo pipefail
HERE="$(cd "$(dirname "$0")/.." && pwd)"; t="$(mktemp -d)"; trap 'rm -rf "$t"' EXIT
printf 'chr1\t100\t0\t0\t0\nchr2\t50\t0\t0\t0\n' > "$t/ref.fai"
printf 'chr1\nchr2\n' > "$t/chroms"
printf 'chr1\t90\t110\nchr1\t80\t95\nchr2\t-5\t10\nchrY\t0\t5\n' > "$t/in.bed"
python3 "$HERE/scripts/normalize_bed.py" --input "$t/in.bed" --fai "$t/ref.fai" --chromosomes "$t/chroms" --output "$t/out.bed" --label TEST >/dev/null
printf 'chr1\t80\t100\nchr2\t0\t10\n' > "$t/expected.bed"; cmp "$t/expected.bed" "$t/out.bed"
printf 'chr1\t0\t60\tDIPLOID\nchr1\t60\t110\tGAIN\n' > "$t/state.bed"
python3 "$HERE/scripts/normalize_copy_state.py" --input "$t/state.bed" --fai "$t/ref.fai" --chromosomes "$t/chroms" --output "$t/state.out.bed" >/dev/null
printf 'chr1\t0\t60\tDIPLOID\nchr1\t60\t100\tGAIN\n' > "$t/state.expected.bed"; cmp "$t/state.expected.bed" "$t/state.out.bed"
printf 'chr1\t0\t60\tDIPLOID\nchr1\t50\t70\tGAIN\n' > "$t/state.overlap.bed"
if python3 "$HERE/scripts/normalize_copy_state.py" --input "$t/state.overlap.bed" --fai "$t/ref.fai" --chromosomes "$t/chroms" --output "$t/should_not_exist" >/dev/null 2>&1; then
    echo "ERROR overlapping copy-state negative test passed" >&2; exit 1
fi
echo "TEST_RESOURCE_NORMALIZATION=PASS"
