#!/usr/bin/env bash
set -Eeuo pipefail
HERE="$(cd "$(dirname "$0")/.." && pwd)"; t="$(mktemp -d)"; trap 'rm -rf "$t"' EXIT
printf 'chr1\t1\t9\nchr1\t2\t10\nchr1\t3\t20\nchr1\t4\t21\nchr1\t6\t15\n' |
    python3 "$HERE/scripts/depth_to_callable.py" --minimum 10 --maximum 20 > "$t/got"
printf 'chr1\t1\t3\nchr1\t5\t6\n' > "$t/expected"
cmp "$t/expected" "$t/got"
echo "TEST_DEPTH_TO_CALLABLE=PASS"
