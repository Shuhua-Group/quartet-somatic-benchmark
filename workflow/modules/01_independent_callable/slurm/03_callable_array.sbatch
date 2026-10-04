#!/usr/bin/env bash
#SBATCH --job-name=Qv3_callable
#SBATCH --array=1-368
#SBATCH --cpus-per-task=4
#SBATCH --mem=16G
#SBATCH --output=slurm_logs/callable_%A_%a.out
#SBATCH --error=slurm_logs/callable_%A_%a.err
set -Eeuo pipefail
: "${QUARTET_CALLABLE_PKG:?QUARTET_CALLABLE_PKG was not exported by the submitter}"
[[ -s "$QUARTET_CALLABLE_PKG/run.sh" ]] || { echo "ERROR missing run.sh: $QUARTET_CALLABLE_PKG/run.sh" >&2; exit 126; }
bash "$QUARTET_CALLABLE_PKG/run.sh" callable-task "$SLURM_ARRAY_TASK_ID"
