#!/usr/bin/env bash
set -Eeuo pipefail
HERE="$(cd "$(dirname "$0")/.." && pwd)"; t="$(mktemp -d)"; trap 'rm -rf "$t"' EXIT
if grep -R 'dirname.*\$0' "$HERE/slurm"/*.sbatch; then
    echo "ERROR Slurm script derives package path from spool-local dollar-zero" >&2; exit 1
fi
[[ "$(grep -l 'QUARTET_CALLABLE_PKG' "$HERE/slurm"/*.sbatch | wc -l | tr -d ' ')" -eq 5 ]]
grep -q -- '--export=ALL,QUARTET_CALLABLE_PKG=' "$HERE/submit_after_preflight.sh"
mkdir -p "$t/pkg"
cat > "$t/pkg/run.sh" <<'SH'
#!/usr/bin/env bash
printf '%s\n' "$*" > "$MOCK_RESULT"
SH
chmod 750 "$t/pkg/run.sh"
MOCK_RESULT="$t/result" QUARTET_CALLABLE_PKG="$t/pkg" SLURM_ARRAY_TASK_ID=17 bash "$HERE/slurm/01_mean_array.sbatch"
[[ "$(cat "$t/result")" == "mean-task 17" ]]
if env -u QUARTET_CALLABLE_PKG SLURM_ARRAY_TASK_ID=17 bash "$HERE/slurm/01_mean_array.sbatch" >/dev/null 2>&1; then
    echo "ERROR missing-package-path negative test passed" >&2; exit 1
fi
echo "TEST_SLURM_PACKAGE_PATH=PASS"
