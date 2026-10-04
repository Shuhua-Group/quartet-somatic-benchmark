#!/usr/bin/env bash
#SBATCH --job-name=Qv3_assemble
#SBATCH --cpus-per-task=4
#SBATCH --mem=24G
#SBATCH --output=slurm_logs/assemble_%j.out
#SBATCH --error=slurm_logs/assemble_%j.err
set -Eeuo pipefail
: "${QUARTET_CALLABLE_PKG:?QUARTET_CALLABLE_PKG was not exported by the submitter}"
[[ -s "$QUARTET_CALLABLE_PKG/run.sh" ]] || { echo "ERROR missing run.sh: $QUARTET_CALLABLE_PKG/run.sh" >&2; exit 126; }
bash "$QUARTET_CALLABLE_PKG/run.sh" assemble
bash "$QUARTET_CALLABLE_PKG/run.sh" gate
