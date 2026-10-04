#!/usr/bin/env bash
set -Eeuo pipefail
HERE="$(cd "$(dirname "$0")/.." && pwd)"; c="$HERE/config/lcl6_rg_contract.tsv"
[[ "$(awk -F '\t' 'NR>1&&$1=="linear"&&$3=="LCL6"{n++}END{print n+0}' "$c")" -eq 3 ]]
[[ "$(awk -F '\t' 'NR>1&&$1=="graph"&&$3=="LCL6"{n++}END{print n+0}' "$c")" -eq 3 ]]
linear="$(awk -F '\t' '$1=="linear"{print $2"\t"$3}' "$c" | sort -u)"
graph="$(awk -F '\t' '$1=="graph"{print $2"\t"$3}' "$c" | sort -u)"
expected_linear="$(printf '%s\tLCL6\n' Quartet_DNA_ILM_Nova_ARD_LCL6_4_20190111 Quartet_DNA_ILM_Nova_ARD_LCL6_5_20190111 Quartet_DNA_ILM_Nova_ARD_LCL6_6_20190111 | sort -u)"
expected_graph="$(printf '%s\tLCL6\n' ARD_LCL6_4_20190111 ARD_LCL6_5_20190111 ARD_LCL6_6_20190111 | sort -u)"
[[ "$linear" == "$expected_linear" ]]
[[ "$graph" == "$expected_graph" ]]
[[ "$linear" != "$graph" ]]
echo "TEST_LCL6_RG_CONTRACT=PASS linear=3 graph=3"
