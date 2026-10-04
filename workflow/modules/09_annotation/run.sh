#!/usr/bin/env bash
set -Eeuo pipefail
PKG=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
source "$PKG/config/project.env"

need() { [[ -s "$1" ]] || { echo "ERROR missing or empty: $1" >&2; exit 2; }; }
check_sha() {
  local path=$1 expected=$2 observed
  observed=$(sha256sum "$path" | awk '{print $1}')
  [[ "$observed" == "$expected" ]] || {
    echo "ERROR frozen SHA256 mismatch: $path expected=$expected observed=$observed" >&2
    exit 3
  }
  echo "FROZEN_SHA256=PASS path=$path sha256=$observed"
}

preflight() {
  need "$FINAL_REGISTRY"
  need "$ANNOTATION_TSV"
  check_sha "$FINAL_REGISTRY" "$EXPECTED_FINAL_REGISTRY_SHA256"
  check_sha "$ANNOTATION_TSV" "$EXPECTED_ANNOTATION_SHA256"
  python3 -m py_compile "$PKG/scripts/build_final_annotation.py"
  echo "FINAL_ANNOTATION_PREFLIGHT=PASS"
}

case "${1:-}" in
  test)
    bash "$PKG/tests/run_tests.sh"
    ;;
  preflight)
    preflight
    ;;
  all)
    preflight
    [[ ! -e "$OUT/completed.txt" ]] || { echo "ERROR output already complete: $OUT" >&2; exit 4; }
    [[ ! -d "$OUT" ]] || { echo "ERROR output directory already exists: $OUT" >&2; exit 4; }
    mkdir -p "$OUT/tables" "$OUT/source_data" "$OUT/contract"
    python3 "$PKG/scripts/build_final_annotation.py" \
      --registry "$FINAL_REGISTRY" \
      --annotation "$ANNOTATION_TSV" \
      --output "$OUT"
    cp "$PKG/config/scientific_contract.tsv" "$OUT/contract/scientific_contract.tsv"
    cp "$PKG/README_CN.md" "$OUT/contract/README_CN.md"
    cp "$PKG/QA_NOTES.md" "$OUT/contract/QA_NOTES.md"
    (
      cd "$OUT"
      find contract tables source_data -type f -size +0c -print0 | sort -z | xargs -0 sha256sum > outputs.sha256
      sha256sum -c outputs.sha256
    )
    date -u '+%Y-%m-%dT%H:%M:%SZ' > "$OUT/completed.txt"
    echo "FINAL_ANNOTATION_SUMMARY_RELEASE=PASS output=$OUT"
    ;;
  bundle)
    need "$OUT/completed.txt"
    (cd "$OUT" && sha256sum -c outputs.sha256)
    STAMP=$(date +%Y%m%d_%H%M%S)
    BUNDLE="$PROJECT_ROOT/Quartet_final_annotation_summary_${STAMP}.tar.gz"
    tar -czf "$BUNDLE" -C "$(dirname "$OUT")" "$(basename "$OUT")"
    sha256sum "$BUNDLE" > "$BUNDLE.sha256"
    echo "BUNDLE=$BUNDLE"
    ;;
  *)
    echo "usage: bash run.sh {test|preflight|all|bundle}" >&2
    exit 64
    ;;
esac
