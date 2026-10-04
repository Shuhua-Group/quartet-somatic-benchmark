#!/usr/bin/env bash
set -Eeuo pipefail
ROOT=$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)
T=$(mktemp -d); trap 'rm -rf "$T"' EXIT
printf 'track_id\tplatform\treference_lane\tsample\tchrom_mode\tbam_pattern\tprovenance\n' > "$T/sources.tsv"
for platform in NGS HiFi; do for lane in linear_GRCh38 graph_CPC1_HPRC1; do for sample in LCL5 LCL6 LCL7 LCL8; do
  printf '%s.%s.%s\t%s\t%s\t%s\tALL\t/tmp/%s.%s.%s.bam\ttest\n' "$platform" "$lane" "$sample" "$platform" "$lane" "$sample" "$platform" "$lane" "$sample"
done; done; done >> "$T/sources.tsv"
python3 "$ROOT/scripts/freeze_tracks.py" --sources "$T/sources.tsv" --output "$T/tracks.tsv" >/dev/null
printf 'variant_id\tchrom\tpos\tref\talt\ttruth_tier\tprimary_family_state\tnegative_confidence_subclass\treview_queue\treview_priority\n' > "$T/review.tsv"
printf 'chr1:10:A:C\tchr1\t10\tA\tC\tTIER1_REFERENCE_ROBUST\tLCL5_BENCHMARK_PRIVATE\tYES\tPRIMARY_REFERENCE_ROBUST\tPRIMARY\n' >> "$T/review.tsv"
printf 'chr1:20:A:G\tchr1\t20\tA\tG\tTIER2_LINEAR_SPECIFIC\tLCL5_BENCHMARK_PRIVATE\tNO\tLINEAR_SPECIFIC\tHIGH\n' >> "$T/review.tsv"
printf 'chr2:30:C:T\tchr2\t30\tC\tT\tTIER2_PANGENOME_RESCUED\tLCL5_BENCHMARK_PRIVATE\tNO\tPANGENOME_RESCUED\tHIGH\n' >> "$T/review.tsv"
printf 'chrX:40:G:A\tchrX\t40\tG\tA\tPRIOR_FAMILY_DISCORDANCE_RESOLUTION\tFAMILY_UNRESOLVED\tNO\tFAMILY_RESOLUTION\tHIGH\n' >> "$T/review.tsv"
python3 "$ROOT/scripts/build_igv_batches.py" --tracks "$T/tracks.tsv" --review-template "$T/review.tsv" --out "$T/out" --fasta /tmp/ref.fa --expected-loci 4 >/dev/null
[[ $(($(wc -l < "$T/out/LCL5.IGV.review_master.tsv")-1)) -eq 4 ]]
[[ $(awk -F '\t' 'NR>1 && $4!=16{n++} END{print n+0}' "$T/out/batch_manifest.tsv") -eq 0 ]]
[[ $(awk -F '\t' 'NR>1{s+=$2} END{print s+0}' "$T/out/internal/queue_counts.tsv") -eq 4 ]]
head -1 "$T/out/LCL5.IGV.review_master.tsv" | grep -q $'variant_id\tchrom\tpos\tref\talt\tbatch_id\tsnapshot_file\tdecision\treason\treviewer_code\treview_date\trules_version'
! head -1 "$T/out/LCL5.IGV.review_master.tsv" | grep -Eq 'truth_tier|review_queue|review_priority'
! cut -f1 "$T/out/batch_manifest.tsv" | grep -Eq 'PRIMARY_REFERENCE_ROBUST|LINEAR_SPECIFIC|PANGENOME_RESCUED|FAMILY_RESOLUTION'
[[ $(($(wc -l < "$T/out/internal/LCL5.IGV.provenance_key.tsv")-1)) -eq 4 ]]
printf 'PASS\tsmoke_test\n'
