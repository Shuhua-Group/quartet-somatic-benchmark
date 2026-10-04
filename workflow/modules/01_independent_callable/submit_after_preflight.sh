#!/usr/bin/env bash
set -Eeuo pipefail
HERE="$(cd "$(dirname "$0")" && pwd)"; source "$HERE/lib/common.sh"
need_cmd sbatch
PRE="$OUT/00_preflight"; need_file "$PRE/completed.txt"; need_file "$PRE/outputs.sha256"
checksum_ok "$PRE/outputs.sha256" >/dev/null
cd "$HERE"; mkdir -p slurm_logs

submit_job() {
    local result
    result="$(sbatch --parsable --export=ALL,QUARTET_CALLABLE_PKG="$HERE",PROJECT_ROOT="$PROJECT_ROOT",OUT="$OUT" "$@")"
    printf '%s\n' "${result%%;*}"
}

j_mean="$(submit_job "$HERE/slurm/01_mean_array.sbatch")"
j_mean_gather="$(submit_job --dependency="afterok:$j_mean" "$HERE/slurm/02_mean_gather.sbatch")"
j_callable="$(submit_job --dependency="afterok:$j_mean_gather" "$HERE/slurm/03_callable_array.sbatch")"
j_callable_gather="$(submit_job --dependency="afterok:$j_callable" "$HERE/slurm/04_callable_gather.sbatch")"
j_finalize="$(submit_job --dependency="afterok:$j_callable_gather" "$HERE/slurm/05_assemble_gate.sbatch")"

printf 'stage\tjob_id\tdependency\n' > "$PRE/slurm_submission.tsv"
printf 'mean_array\t%s\tNONE\nmean_gather\t%s\tafterok:%s\ncallable_array\t%s\tafterok:%s\ncallable_gather\t%s\tafterok:%s\nassemble_gate\t%s\tafterok:%s\n' \
    "$j_mean" "$j_mean_gather" "$j_mean" "$j_callable" "$j_mean_gather" "$j_callable_gather" "$j_callable" "$j_finalize" "$j_callable_gather" >> "$PRE/slurm_submission.tsv"
cp "$PRE/slurm_submission.tsv" "$HERE/slurm_submission.latest.tsv"
cat "$PRE/slurm_submission.tsv"
echo "SLURM_CHAIN=SUBMITTED package=$HERE no_time_limit=TRUE"
