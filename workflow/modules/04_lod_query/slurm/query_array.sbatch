#!/usr/bin/env bash
#SBATCH --job-name=LCL5_LOD
#SBATCH --cpus-per-task=8
#SBATCH --mem=48G
# No wall-time limit is imposed here; site policy may add one at submission.
set -Eeuo pipefail
PACKAGE_ROOT=$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd); export PACKAGE_ROOT
CONFIG=${CONFIG:-$PACKAGE_ROOT/config/project.env}; export CONFIG
exec "$PACKAGE_ROOT/scripts/02_query_task.sh" "${SLURM_ARRAY_TASK_ID:?}"
