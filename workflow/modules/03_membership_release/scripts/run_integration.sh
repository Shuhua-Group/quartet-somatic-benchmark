#!/usr/bin/env bash
set -Eeuo pipefail

PKG_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
source "$PKG_DIR/config/project.env"
STAMP="${STAMP:-$(date +%Y%m%d_%H%M%S)}"
OUT="${OUT:-$OUT_BASE/$STAMP}"
REPORT="$PROJECT_ROOT/Quartet_final_membership_integration_${STAMP}.txt"

fail() { echo "FINAL_INTEGRATION=FAIL reason=$*"; exit 90; }
need() { [[ -s "$1" ]] || fail "missing_or_empty=$1"; }
sha_is() {
    local path="$1" expected="$2" label="$3" observed
    observed="$(sha256sum "$path" | awk '{print $1}')"
    [[ "$observed" == "$expected" ]] || fail "sha256_mismatch label=$label observed=$observed expected=$expected"
    echo "FROZEN_SHA256=PASS label=$label sha256=$observed"
}
bed_ids() {
    local a="$1" b="$2" out="$3"
    bedtools intersect -a "$a" -b "$b" -f 1.0 -wa -u | cut -f4 | sort -u > "$out"
}
wait_batch() {
    local pid rc=0
    for pid in "$@"; do wait "$pid" || rc=1; done
    [[ "$rc" -eq 0 ]] || fail "parallel_intersection_failed"
}
bed_ok() {
    local bed="$1" label="$2"
    awk -F '\t' 'NR==FNR{len[$1]=$2;rank[$1]=++n;next}
      NF!=3||!($1 in len)||$2!~/^[0-9]+$/||$3!~/^[0-9]+$/||$2<0||$3<=$2||$3>len[$1]{exit 41}
      {r=rank[$1];if(NR>FNR+1&&(r<pr||(r==pr&&$2<=pe)))exit 42;pr=r;pe=$3}' "$FAI" "$bed" || fail "BED_structure=$label"
}

for cmd in bash awk sort find cut sha256sum bedtools bcftools python3 gzip; do command -v "$cmd" >/dev/null || fail "missing_command=$cmd"; done
for f in "$REFERENCE" "$FAI" "$CROSSWALK" "$POSTMANUAL_MEMBERSHIP" "$SHARED_BED" "$PANGENOME_RESCUED_BED" "$LINEAR_SPECIFIC_BED" "$CALLABLE_STATUS" "$CNV_LOH_EXCLUSION_BED" "$COPY_STATE_BED" "$SMAHT_EASY_BED" "$SMAHT_DIFFICULT_BED" "$SMAHT_EXTREME_BED" "$FAMILY_CORRECTIONS"; do need "$f"; done
[[ ! -e "$OUT" ]] || fail "output_exists_refusing_overwrite=$OUT"
mkdir -p "$OUT"/{00_contract,01_intersections,02_registry,03_benchmark_regions,04_vcf,05_release_gate,tmp}

exec > >(tee "$REPORT") 2>&1
echo "===== LCL5 FINAL MEMBERSHIP INTEGRATION ====="
date -Is; hostname
echo "PACKAGE=$PKG_DIR"
echo "OUTPUT_DIR=$OUT"

echo; echo "===== FROZEN INPUT IDENTITY ====="
sha_is "$CROSSWALK" "$EXPECTED_CROSSWALK_SHA256" crosswalk
sha_is "$POSTMANUAL_MEMBERSHIP" "$EXPECTED_POSTMANUAL_SHA256" postmanual_membership
sha_is "$SHARED_BED" "$EXPECTED_SHARED_SHA256" shared_callable
sha_is "$PANGENOME_RESCUED_BED" "$EXPECTED_PANGENOME_RESCUED_SHA256" pangenome_rescued_callable
sha_is "$LINEAR_SPECIFIC_BED" "$EXPECTED_LINEAR_SPECIFIC_SHA256" linear_specific_callable
(cd "$CALLABLE_RELEASE" && sha256sum -c outputs.sha256 >/dev/null) || fail "callable_release_checksum"
(cd "$NORMALIZED_RESOURCE_DIR/.." && sha256sum -c outputs.sha256 >/dev/null) || fail "callable_preflight_resource_checksum"
[[ "$(awk -F '\t' '$1=="status"{print $2}' "$CALLABLE_STATUS")" == "INDEPENDENT_SOMATIC_CALLABLE_READY" ]] || fail "callable_status"
[[ "$(awk -F '\t' '$1=="final_truth_claim"{print $2}' "$CALLABLE_STATUS")" == "PENDING_SEPARATE_FROZEN_MEMBERSHIP_INTEGRATION" ]] || fail "unexpected_prior_truth_claim"
cp "$PKG_DIR/config/scientific_contract.tsv" "$OUT/00_contract/"
sha256sum "$REFERENCE" "$FAI" "$CROSSWALK" "$POSTMANUAL_MEMBERSHIP" "$SHARED_BED" "$PANGENOME_RESCUED_BED" "$LINEAR_SPECIFIC_BED" "$CNV_LOH_EXCLUSION_BED" "$COPY_STATE_BED" "$SMAHT_EASY_BED" "$SMAHT_DIFFICULT_BED" "$SMAHT_EXTREME_BED" "$FAMILY_CORRECTIONS" > "$OUT/00_contract/input_manifest.sha256"

echo; echo "===== EXACT-ALLELE SPANS ====="
python3 - "$CROSSWALK" "$OUT/01_intersections/review_1613.ref_span.bed" <<'PY'
import csv,sys
rows=list(csv.DictReader(open(sys.argv[1]),delimiter='\t'))
rank={f'chr{i}':i for i in range(1,23)};rank['chrX']=23
rows.sort(key=lambda r:(rank[r['chrom']],int(r['pos']),r['ref'],r['alt']))
with open(sys.argv[2],'w') as w:
    for r in rows:
        s=int(r['pos'])-1
        w.write(f"{r['chrom']}\t{s}\t{s+len(r['ref'])}\t{r['variant_id']}\n")
print(f"ALLELE_SPANS=PASS rows={len(rows)}")
PY
ALL="$OUT/01_intersections/review_1613.ref_span.bed"
echo "parallel_intersections=4"
pids=()
bed_ids "$ALL" "$SHARED_BED" "$OUT/01_intersections/shared.ids.txt" & pids+=("$!")
bed_ids "$ALL" "$PANGENOME_RESCUED_BED" "$OUT/01_intersections/pangenome_rescued_mask.ids.txt" & pids+=("$!")
bed_ids "$ALL" "$LINEAR_SPECIFIC_BED" "$OUT/01_intersections/linear_specific_mask.ids.txt" & pids+=("$!")
bed_ids "$ALL" "$CNV_LOH_EXCLUSION_BED" "$OUT/01_intersections/cnv_exclusion.ids.txt" & pids+=("$!")
wait_batch "${pids[@]}"
pids=()
bed_ids "$ALL" "$SMAHT_EASY_BED" "$OUT/01_intersections/easy.ids.txt" & pids+=("$!")
bed_ids "$ALL" "$SMAHT_DIFFICULT_BED" "$OUT/01_intersections/difficult.ids.txt" & pids+=("$!")
bed_ids "$ALL" "$SMAHT_EXTREME_BED" "$OUT/01_intersections/extreme.ids.txt" & pids+=("$!")
wait_batch "${pids[@]}"
bedtools intersect -a "$ALL" -b "$COPY_STATE_BED" -f 1.0 -wa -wb |
    awk -F '\t' 'BEGIN{OFS="\t";print "variant_id","copy_state"}{print $4,$8}' > "$OUT/01_intersections/copy_state_map.tsv"

echo; echo "===== CORRECTED MEMBERSHIP / REGIONAL ELIGIBILITY ====="
python3 "$PKG_DIR/scripts/build_registry.py" \
    --crosswalk "$CROSSWALK" --membership "$POSTMANUAL_MEMBERSHIP" \
    --shared-ids "$OUT/01_intersections/shared.ids.txt" \
    --rescued-mask-ids "$OUT/01_intersections/pangenome_rescued_mask.ids.txt" \
    --specific-mask-ids "$OUT/01_intersections/linear_specific_mask.ids.txt" \
    --cnv-exclusion-ids "$OUT/01_intersections/cnv_exclusion.ids.txt" \
    --easy-ids "$OUT/01_intersections/easy.ids.txt" \
    --difficult-ids "$OUT/01_intersections/difficult.ids.txt" \
    --extreme-ids "$OUT/01_intersections/extreme.ids.txt" \
    --copy-state-map "$OUT/01_intersections/copy_state_map.tsv" \
    --family-corrections "$FAMILY_CORRECTIONS" \
    --output-dir "$OUT/02_registry"
cat "$OUT/02_registry/membership_waterfall.tsv"

echo; echo "===== BENCHMARK REGIONS ====="
HOLD="$OUT/02_registry/LCL5.hold.ref_span.bed"
bedtools subtract -a "$SHARED_BED" -b "$HOLD" | bedtools sort -faidx "$FAI" -i - | bedtools merge -i - > "$OUT/03_benchmark_regions/LCL5.primary.shared_callable.minus_hold.GRCh38.bed"
{ cat "$SHARED_BED"; cat "$LINEAR_SPECIFIC_BED"; } | bedtools sort -faidx "$FAI" -i - | bedtools merge -i - | bedtools subtract -a - -b "$HOLD" > "$OUT/03_benchmark_regions/LCL5.linear_family_callable.minus_hold.GRCh38.bed"
{ cat "$SHARED_BED"; cat "$PANGENOME_RESCUED_BED"; } | bedtools sort -faidx "$FAI" -i - | bedtools merge -i - | bedtools subtract -a - -b "$HOLD" > "$OUT/03_benchmark_regions/LCL5.graph_family_callable.minus_hold.GRCh38.bed"
for spec in \
    "primary|$OUT/03_benchmark_regions/LCL5.primary.shared_callable.minus_hold.GRCh38.bed" \
    "linear|$OUT/03_benchmark_regions/LCL5.linear_family_callable.minus_hold.GRCh38.bed" \
    "graph|$OUT/03_benchmark_regions/LCL5.graph_family_callable.minus_hold.GRCh38.bed"; do
    label="${spec%%|*}"; bed="${spec#*|}"; bed_ok "$bed" "$label"
    [[ "$(bedtools intersect -a "$HOLD" -b "$bed" -u | awk 'END{print NR+0}')" -eq 0 ]] || fail "hold_overlap=$label"
    [[ "$(bedtools intersect -a "$bed" -b "$CNV_LOH_EXCLUSION_BED" -u | awk 'END{print NR+0}')" -eq 0 ]] || fail "cnv_overlap=$label"
    printf '%s\t%s\t%s\t%s\n' "$label" "$(awk 'END{print NR+0}' "$bed")" "$(awk '{n+=$3-$2}END{printf "%.0f",n}' "$bed")" "$(sha256sum "$bed"|awk '{print $1}')"
done | { printf 'region\tintervals\tbp\tsha256\n'; cat; } > "$OUT/03_benchmark_regions/benchmark_region_metrics.tsv"
cat "$OUT/03_benchmark_regions/benchmark_region_metrics.tsv"

echo; echo "===== NORMALIZED / INDEXED VCF RELEASE ====="
for label in primary.membership primary.scoring linear_specific.membership linear_specific.scoring pangenome_rescued.membership pangenome_rescued.scoring all_positive.membership hold artifact; do
    input="$OUT/02_registry/LCL5.${label}.tsv"
    raw="$OUT/tmp/LCL5.${label}.raw.vcf"
    final="$OUT/04_vcf/LCL5.${label}.GRCh38.vcf.gz"
    python3 "$PKG_DIR/scripts/write_vcf.py" --registry "$input" --fai "$FAI" --output "$raw"
    bcftools norm -f "$REFERENCE" -c e "$raw" -Ou | bcftools sort -Oz -o "$final"
    bcftools index -f -t "$final"
    expected="$(awk 'NR>1{n++}END{print n+0}' "$input")"
    observed="$(bcftools view -H "$final" | awk 'END{print NR+0}')"
    [[ "$observed" -eq "$expected" ]] || fail "VCF_count label=$label observed=$observed expected=$expected"
    echo "VCF=PASS label=$label records=$observed"
done

echo; echo "===== RELEASE QA ====="
python3 - "$OUT/02_registry/LCL5.final_membership_registry.GRCh38.tsv" <<'PY'
import csv,sys,collections
r=list(csv.DictReader(open(sys.argv[1]),delimiter='\t'))
assert len(r)==1613 and len({x['variant_id'] for x in r})==1613
assert sum(x['final_igv_disposition']=='IGV_PASS' for x in r)==1595
assert sum(x['release_layer'].startswith('PRIMARY_') for x in r)==1558
assert sum(x['release_layer']=='EXTENSION_LINEAR_SPECIFIC' for x in r)==21
assert sum(x['release_layer']=='EXTENSION_PANGENOME_RESCUED' for x in r)==16
assert sum(x['family_state_correction_applied']=='1' for x in r)==100
print('REGISTRY_FINAL_QA=PASS')
PY
printf 'status\tFINAL_MEMBERSHIP_AND_SCORING_REGIONS_READY\nversion\t0.1.1\nmembership_records\t1595\nprimary_membership\t1558\nlinear_specific_membership\t21\npangenome_rescued_membership\t16\nhold_records\t17\nartifact_records\t1\ncopy_state\tANNOTATION_ONLY\nbenchmark_region_policy\tMATCHED_ARCHITECTURE_CALLABLE_MINUS_17_HOLD_SPANS\nartifact_bed_policy\tCONFIRMED_NEGATIVE_NOT_AUTOMATICALLY_SUBTRACTED\nold_partitions\tWITHDRAWN_DO_NOT_USE\ntime\t%s\n' "$(date -Is)" > "$OUT/05_release_gate/STATUS.tsv"
(cd "$OUT" && find 00_contract 01_intersections 02_registry 03_benchmark_regions 04_vcf 05_release_gate -type f ! -name outputs.sha256 -print0 | sort -z | xargs -0 sha256sum > 05_release_gate/outputs.sha256)
(cd "$OUT" && sha256sum -c 05_release_gate/outputs.sha256 >/dev/null) || fail "release_checksum"
echo "FINAL_MEMBERSHIP_INTEGRATION=PASS"
echo "OUTPUT_DIR=$OUT"
echo "REPORT=$REPORT"
