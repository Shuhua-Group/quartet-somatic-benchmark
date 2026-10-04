#!/usr/bin/env bash
set -Eeuo pipefail
source "$CONFIG"
manifest="$OUT_ROOT/lod/lod_tasks.tsv"
task_id=$(awk -F'\t' 'NR>1&&$2=="HIFI"&&$3==30&&$4==17&&$5=="chr22"{print $1}' "$manifest")
[[ -n "$task_id" ]] || { echo "ERROR smoke task not found" >&2; exit 3; }
out="$OUT_ROOT/lod/query/HIFI/30x/seed17/chr22"
printf 'metric\tvalue\n'
printf 'task_id\t%s\n' "$task_id"
printf 'output_dir\t%s\n' "$out"
for file in task_contract.txt achieved_depth.tsv region_confinement.tsv vcf.samples.txt outputs.sha256 completed.txt; do
    [[ -s "$out/$file" ]] && state=PASS || state=MISSING
    printf '%s\t%s\n' "$file" "$state"
done
[[ -s "$out/query.vcf.gz" ]] && printf 'query_vcf\tPASS\n' || printf 'query_vcf\tMISSING\n'
[[ -s "$out/query.vcf.gz.tbi" ]] && printf 'query_vcf_index\tPASS\n' || printf 'query_vcf_index\tMISSING\n'
[[ -s "$out/completed.txt" ]] || exit 4
grep -q $'^region_outside_calls\t0$' "$out/region_confinement.tsv" || { echo "ERROR region confinement failed" >&2; exit 5; }
grep -qx 'LCL5' "$out/vcf.samples.txt" || { echo "ERROR sample audit failed" >&2; exit 5; }
(cd "$out" && sha256sum -c outputs.sha256)
echo "SMOKE_AUDIT=PASS"
