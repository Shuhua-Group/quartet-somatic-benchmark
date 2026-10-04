#!/usr/bin/env bash
set -Eeuo pipefail
PKG=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
source "$PKG/config/project.env"
mkdir -p "$OUT"

case "${1:-}" in
  annotate)
    [[ ! -e "$OUT/annotation" ]] || { echo "ERROR refusing to overwrite $OUT/annotation" >&2; exit 4; }
    mkdir -p "$OUT/annotation"
    python3 "$PKG/scripts/build_annotation_input.py" "$CROSSWALK" "$OUT/annotation/review_registry_1613.tsv"
    python3 "$PKG/scripts/annotate_vep_rest.py" \
      "$OUT/annotation/review_registry_1613.tsv" \
      "$OUT/annotation/review_registry_1613.vep.tsv" \
      --raw-json "$OUT/annotation/review_registry_1613.vep.raw.json" \
      --metadata-json "$OUT/annotation/ensembl_release_metadata.json"
    if [[ -n "$CLINVAR_VCF" ]]; then
      [[ -s "$CLINVAR_VCF" ]] || { echo "ERROR missing frozen CLINVAR_VCF=$CLINVAR_VCF" >&2; exit 2; }
      cp "$CLINVAR_VCF" "$OUT/annotation/clinvar.GRCh38.frozen.vcf.gz"
      CLINVAR_LOCAL="$OUT/annotation/clinvar.GRCh38.frozen.vcf.gz"
      CLINVAR_SOURCE="LOCAL_FROZEN_FILE"
    else
      curl -fL --retry 5 --retry-delay 5 "$CLINVAR_URL" -o "$OUT/annotation/clinvar.GRCh38.frozen.vcf.gz"
      CLINVAR_LOCAL="$OUT/annotation/clinvar.GRCh38.frozen.vcf.gz"
      CLINVAR_SOURCE="$CLINVAR_URL"
    fi
    python3 "$PKG/scripts/merge_clinvar_somatic.py" \
      "$OUT/annotation/review_registry_1613.vep.tsv" \
      "$CLINVAR_LOCAL" \
      "$OUT/annotation/review_registry_1613.vep.clinvar.tsv"
    {
      printf 'field\tvalue\n'
      printf 'clinvar_source\t%s\n' "$CLINVAR_SOURCE"
      printf 'clinvar_sha256\t%s\n' "$(sha256sum "$CLINVAR_LOCAL" | awk '{print $1}')"
      printf 'retrieved_at\t%s\n' "$(date -Is)"
    } > "$OUT/annotation/annotation_source_contract.tsv"
    python3 "$PKG/scripts/summarize_annotation.py" \
      "$OUT/annotation/review_registry_1613.vep.clinvar.tsv" \
      "$OUT/annotation/annotation_summary.tsv"
    (cd "$OUT/annotation" && sha256sum review_registry_1613.tsv review_registry_1613.vep.tsv review_registry_1613.vep.raw.json ensembl_release_metadata.json clinvar.GRCh38.frozen.vcf.gz review_registry_1613.vep.clinvar.tsv annotation_summary.tsv annotation_source_contract.tsv > outputs.sha256)
    date -Is > "$OUT/annotation/completed.txt"
    ;;
  collect-igv)
    [[ ! -e "$OUT/cases" ]] || { echo "ERROR refusing to overwrite $OUT/cases" >&2; exit 4; }
    mkdir -p "$OUT/cases"
    python3 "$PKG/scripts/build_case_manifest.py" "$TIER2_MEMBERSHIP" "$TIER2_SHIFTS" "$IGV_REVIEW_MASTER" "$OUT/cases"
    ;;
  audit)
    [[ -s "$OUT/annotation/completed.txt" ]] || { echo "ANNOTATION_NOT_COMPLETE"; exit 2; }
    [[ -s "$OUT/cases/completed.txt" ]] || { echo "IGV_CASE_COLLECTION_NOT_COMPLETE"; exit 3; }
    (cd "$OUT/annotation" && sha256sum -c outputs.sha256)
    (cd "$OUT/cases" && sha256sum -c outputs.sha256)
    echo "VEP_CLINVAR_CASE_GATE=PASS"
    ;;
  bundle)
    bash "$PKG/run.sh" audit
    stamp=$(date +%Y%m%d_%H%M%S)
    bundle="$PROJECT_ROOT/Quartet_VEP_ClinVar_cases_results_${stamp}.tar.gz"
    tar -czf "$bundle" -C "$PROJECT_ROOT" "$(basename "$OUT")"
    sha256sum "$bundle" > "$bundle.sha256"
    echo "BUNDLE=$bundle"
    ;;
  *) echo "usage: bash run.sh {annotate|collect-igv|audit|bundle}" >&2; exit 64 ;;
esac
