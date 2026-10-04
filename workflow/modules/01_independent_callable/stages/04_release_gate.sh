#!/usr/bin/env bash
set -Eeuo pipefail
ROOT_DIR="$(cd "$(dirname "$0")/.." && pwd)"; source "$ROOT_DIR/lib/common.sh"
for marker in "$OUT/00_preflight/completed.txt" "$OUT/01_depth_means/completed.txt" "$OUT/02_dataset_callable/completed.txt" "$OUT/03_family_masks/completed.txt"; do need_file "$marker"; done
[[ "$(find "$OUT/01_depth_means" -mindepth 3 -maxdepth 3 -name completed.txt -size +0c | wc -l)" -eq 368 ]] || exit 41
[[ "$(find "$OUT/02_dataset_callable" -mindepth 3 -maxdepth 3 -name completed.txt -size +0c | wc -l)" -eq 368 ]] || exit 41
checksum_ok "$OUT/00_preflight/outputs.sha256" >/dev/null
checksum_ok "$OUT/03_family_masks/outputs.sha256" >/dev/null
python3 "$ROOT_DIR/scripts/audit_no_leakage.py" --root "$ROOT_DIR"

d="$OUT/04_release_gate"; mkdir -p "$d"
cp "$OUT/03_family_masks/shared.somatic_eligible.bed" "$d/LCL5.shared.somatic_callable.GRCh38.bed"
cp "$OUT/03_family_masks/pangenome_rescued.somatic_eligible.bed" "$d/LCL5.pangenome_rescued.somatic_callable.GRCh38.bed"
cp "$OUT/03_family_masks/linear_specific.somatic_eligible.bed" "$d/LCL5.linear_specific.somatic_callable.GRCh38.bed"
cp "$OUT/03_family_masks/region_waterfall.tsv" "$d/region_waterfall.tsv"
cp "$OUT/03_family_masks/copy_state_coverage.tsv" "$d/copy_state_coverage.tsv"
cp "$OUT/03_family_masks/context_coverage.tsv" "$d/context_coverage.tsv"
printf 'status\tINDEPENDENT_SOMATIC_CALLABLE_READY\nversion\t0.3.2\npositive_universe\tREFERENCE_FASTA_ACGT_ONLY\ndataset_tasks\t368/368\nlinear_family_members\t8\ngraph_family_members\t8\nnegative_exclusions\tSMAHT_EXTREME_PLUS_CANONICAL_CNV_LOH\ncopy_state\tANNOTATION_ONLY\nsame_family_germline_mask_consumed\tNO\npositive_copy_neutral_core_consumed\tNO\nreview_or_candidate_membership_consumed\tNO\nfinal_truth_claim\tPENDING_SEPARATE_FROZEN_MEMBERSHIP_INTEGRATION\ntime\t%s\n' "$(timestamp)" > "$d/STATUS.tsv"
sha256sum "$d"/*.bed "$d"/*.tsv > "$d/outputs.sha256"; timestamp > "$d/completed.txt"
echo "RELEASE_GATE=PASS status=INDEPENDENT_SOMATIC_CALLABLE_READY"
