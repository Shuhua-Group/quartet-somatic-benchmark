#!/usr/bin/env bash
set -Eeuo pipefail

ROOT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
source "$ROOT_DIR/config/project.env"
DATASETS="${DATASETS_TSV:-$ROOT_DIR/config/datasets.tsv}"
CHROMS="$ROOT_DIR/config/chromosomes.txt"

need_cmd() { command -v "$1" >/dev/null 2>&1 || { echo "ERROR command not found: $1" >&2; exit 1; }; }
need_file() { [[ -s "$1" ]] || { echo "ERROR missing or empty: $1" >&2; exit 1; }; }
timestamp() { date '+%Y-%m-%dT%H:%M:%S%z'; }
file_bytes() { stat -c '%s' "$1" 2>/dev/null || stat -f '%z' "$1"; }
bed_bp() { awk 'BEGIN{n=0} !/^#/&&NF>=3{n+=$3-$2} END{printf "%.0f\n",n}' "$1"; }
bed_n() { awk '!/^#/&&NF>=3{n++} END{print n+0}' "$1"; }

dataset_field() {
    local dataset="$1" column="$2"
    awk -F '\t' -v d="$dataset" -v c="$column" '
        NR==1{for(i=1;i<=NF;i++)h[$i]=i;next}
        $1==d{print $h[c];found=1;exit}
        END{if(!found)exit 1}' "$DATASETS"
}

resolve_bam() {
    local dataset="$1" chrom="$2" mode template
    mode="$(dataset_field "$dataset" bam_mode)"
    template="$(dataset_field "$dataset" bam_template)"
    if [[ "$mode" == sharded ]]; then
        printf '%s\n' "${template//\{chrom\}/$chrom}"
    else
        printf '%s\n' "$template"
    fi
}

task_row() {
    local task_id="$1"
    awk -F '\t' -v id="$task_id" 'NR>1&&$1==id{print;found=1;exit}END{if(!found)exit 1}' "$OUT/00_preflight/tasks.tsv"
}

checksum_ok() { (cd "$(dirname "$1")" && sha256sum -c "$(basename "$1")"); }
