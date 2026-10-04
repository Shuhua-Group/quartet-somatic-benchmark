#!/usr/bin/env bash
set -Eeuo pipefail
IFS=$'\n\t'
ROOT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
source "$ROOT_DIR/config/project.env"
CHRS=(chr1 chr2 chr3 chr4 chr5 chr6 chr7 chr8 chr9 chr10 chr11 chr12 chr13 chr14 chr15 chr16 chr17 chr18 chr19 chr20 chr21 chr22 chrX)
die(){ printf 'ERROR\t%s\n' "$*" >&2; exit 1; }
need_file(){ [[ -s "$1" ]] || die "missing/empty file: $1"; }
need_cmd(){ command -v "$1" >/dev/null 2>&1 || [[ -x "$1" ]] || die "missing executable: $1"; }
subst_chr(){ printf '%s' "${1//\{CHR\}/$2}"; }
stage_dir(){ printf '%s/%s_%s' "$WORK_ROOT" "$1" "$2"; }
chr_from_task(){ local i="${TASK_ID:-${SLURM_ARRAY_TASK_ID:-}}"; [[ "$i" =~ ^([0-9]|1[0-9]|2[0-2])$ ]] || die 'TASK_ID must be 0..22'; printf '%s' "${CHRS[$i]}"; }
mark_done(){ date -Is > "$1/completed.txt"; }
