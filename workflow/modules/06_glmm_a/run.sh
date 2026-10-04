#!/usr/bin/env bash
set -euo pipefail
HERE=$(cd "$(dirname "$0")" && pwd)
case "${1:-all}" in
test)
  python3 -m py_compile "$HERE/scripts/"*.py
  if command -v Rscript >/dev/null 2>&1; then
    Rscript -e "parse(file='$HERE/scripts/run_main_glmm_a.R');parse(file='$HERE/scripts/copy_neutral_glmm.R');parse(file='$HERE/scripts/audit_main_glmm_a.R');cat('GLMM_A_PARSE=PASS\n')"
  else
    echo "GLMM_A_R_PARSE=DEFERRED_TO_R_CI"
  fi
  exit 0
  ;;
esac
source "$HERE/config/project.env"
case "${1:-all}" in
fit-main)
  : "${GLMM_A_MAIN_OUT:?export GLMM_A_MAIN_OUT}"
  mkdir -p "$GLMM_A_MAIN_OUT"
  OMP_NUM_THREADS="${NCORES:-4}" OPENBLAS_NUM_THREADS="${NCORES:-4}" \
    "$MATCHED_ENV/bin/Rscript" "$HERE/scripts/run_main_glmm_a.R" "$INPUT_VAF" "$GLMM_A_MAIN_OUT" "${NCORES:-4}"
  exit 0
  ;;
all) ;;
*) echo "usage: bash run.sh {test|fit-main|all}" >&2; exit 64 ;;
esac
MATCHED="$MATCHED_RERUN"; OLD="$OLD_FREEZE"; ENV="$MATCHED_ENV"
STAMP=$(date +%Y%m%d_%H%M%S); OUT="$GLMM_ROOT/GLMM_A_closeout_$STAMP"; mkdir -p "$OUT/input" "$OUT/copy_neutral"
echo "OUTPUT_DIR=$OUT"
trap 'rc=$?; if [[ $rc -ne 0 ]]; then printf "exit_status\t%s\n" "$rc" > "$OUT/failed.txt"; fi; exit $rc' EXIT
for p in "$INPUT_VAF" "$CNV_LOH_EXCLUSION" "$COPY_NEUTRAL" "$ENV/bin/Rscript"; do [[ -s $p ]] || { echo "MISSING $p" >&2; exit 2; }; done
command -v bedtools >/dev/null 2>&1 || { echo "MISSING executable: bedtools" >&2; exit 2; }
python3 "$HERE/scripts/compare_coefficients.py" --matched "$MATCHED" --old "$OLD" --out "$OUT" --abs-tol "$ABS_TOL" --rel-tol "$REL_TOL"
"$ENV/bin/Rscript" "$HERE/scripts/audit_main_glmm_a.R" "$MATCHED" "$OUT/main_corrected_model_gate_summary.tsv"
python3 "$HERE/scripts/annotate_copy_state.py" --input "$INPUT_VAF" --exclude "$CNV_LOH_EXCLUSION" --neutral "$COPY_NEUTRAL" --output "$OUT/input/target_vaf_model.copy_state_annotated.tsv.gz" --contract "$OUT/copy_state_annotation_contract.tsv"
"$ENV/bin/Rscript" "$HERE/scripts/copy_neutral_glmm.R" "$OUT/input/target_vaf_model.copy_state_annotated.tsv.gz" "$OUT/copy_neutral"
cp "$OUT/copy_neutral/copy_neutral_model_gate_summary.tsv" "$OUT/"
python3 "$HERE/scripts/exact_unit_sensitivity.py" \
  --input "$OUT/input/target_vaf_model.copy_state_annotated.tsv.gz" \
  --copy-state COPY_NEUTRAL_NO_LOH \
  --output "$OUT/copy_neutral_exact_unit"
python3 "$HERE/scripts/finalize.py" --matched "$MATCHED" --old "$OLD" --out "$OUT"
cp -R "$HERE/scripts" "$HERE/config" "$HERE/VERSION" "$OUT/"
(cd "$OUT" && find . -type f ! -name outputs.sha256 -print0 | sort -z | xargs -0 sha256sum > outputs.sha256)
printf "completed_at\t%s\noverall\tPASS\n" "$(date -Is)" > "$OUT/completed.txt"
echo "GLMM_A_CLOSEOUT=PASS"
