#!/usr/bin/env bash
set -Eeuo pipefail
ROOT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
fail=0

if grep -R -n -E '/mnt/share9|/share(1|13)?/|/Users/xiatang|tangxia@|harbor\.singularity' \
    "$ROOT_DIR" --exclude='project.env' --exclude='public_release_audit.sh' --exclude='*.pyc' --exclude='.git' --exclude-dir='.git'; then
    echo "ERROR private/site-specific path found" >&2
    fail=1
fi

if find "$ROOT_DIR" -type f \( -name '*.bam' -o -name '*.cram' -o -name '*.vcf.gz' -o -name '*.xlsx' \) | grep -q .; then
    echo "ERROR data file included in source repository" >&2
    fail=1
fi

if find "$ROOT_DIR" -type f \( -name '*.pyc' -o -name '.DS_Store' \) | grep -q . || \
   find "$ROOT_DIR" -type d -name '__pycache__' | grep -q .; then
    echo "ERROR generated cache/desktop metadata included" >&2
    fail=1
fi

while IFS= read -r module; do
    if [[ ! -s "$module/README.md" ]]; then
        echo "ERROR public module lacks English README.md: ${module#"$ROOT_DIR/"}" >&2
        fail=1
    fi
    if [[ ! -s "$module/VERSION" ]]; then
        echo "ERROR public module lacks VERSION: ${module#"$ROOT_DIR/"}" >&2
        fail=1
    fi
done < <(find "$ROOT_DIR/workflow/modules" -mindepth 1 -maxdepth 1 -type d | sort)

for required in \
    schemas/reviewer_decisions.header.tsv \
    schemas/dual_review_comparison.header.tsv \
    docs/analysis_contract.md \
    docs/manuscript_analysis_map.md \
    docs/known_limitations.md \
    release/CONTRACT.json \
    score_positive.py
do
    [[ -s "$ROOT_DIR/$required" ]] || { echo "ERROR missing public contract: $required" >&2; fail=1; }
done

python3 - "$ROOT_DIR/release/CONTRACT.json" <<'PY'
import json, sys
contract = json.load(open(sys.argv[1], encoding="utf-8"))
assert contract["version"] == "1.0"
assert contract["zenodo_doi"] == "10.5281/zenodo.23131138"
assert contract["positive_n"] == 1191
assert sum(contract["positive_tiers"].values()) == 1191
assert contract["callable_region_bp"] == 2140707721
assert contract["callable_region_intervals"] == 11006084
assert contract["all_positive_sites_in_callable"] is True
assert contract["bed_revision_date"] == "2026-11-02"
assert contract["files_sha256"]["Chinese_Quartet_LCL5_somatic_benchmark_v1.0_GRCh38_HPRC1CPC1.regions.bed.gz"] == "edfb3d05fef0cd849454c9747d12cf3d1c72fa5f7945b59b77296f2fdd9cbe84"
assert len(contract["files_sha256"]) == 7
assert contract["files_sha256"]["Chinese_Quartet_LCL5_original_IGV_1191_v1.0.zip"] == "7be31cdcd4c4659e8049c8aa28327b7ddb39815e91faad870620f45da089ab74"
print("RELEASE_V1_CONTRACT=PASS")
PY

if grep -q -E 'v2\.0|23125107|Chinese_Quartet_benchmark_v2' "$ROOT_DIR/README.md" "$ROOT_DIR/CITATION.cff"; then
    echo "ERROR outdated public citation or download path" >&2
    fail=1
fi

analysis_page_count=$(find "$ROOT_DIR/analysis" -mindepth 2 -maxdepth 2 -type f -name README.md | wc -l | tr -d ' ')
[[ "$analysis_page_count" == "9" ]] || {
    echo "ERROR expected 9 reader-facing analysis pages, observed $analysis_page_count" >&2
    fail=1
}
if find "$ROOT_DIR/analysis" -type f \( -name '*.py' -o -name '*.R' -o -name '*.sh' -o -name '*.sbatch' \) | grep -q .; then
    echo "ERROR implementation code duplicated into reader-facing analysis layer" >&2
    fail=1
fi

if grep -R -n -E 'provisional_truth=1223|validation_required=272|unresolved=117' \
    "$ROOT_DIR/workflow" --exclude='*.md' --exclude='scientific_contract.tsv'; then
    echo "ERROR withdrawn partition found in executable workflow" >&2
    fail=1
fi

[[ -s "$ROOT_DIR/docs/pan4somatic_interface.md" ]] || { echo "ERROR missing pan4somatic interface" >&2; fail=1; }
[[ -s "$ROOT_DIR/LICENSE" ]] || { echo "ERROR missing software licence" >&2; fail=1; }
[[ -s "$ROOT_DIR/CITATION.cff" ]] || { echo "ERROR missing CITATION.cff" >&2; fail=1; }
# Only the repository-specific overview belongs in the public source tree.
if [[ -d "$ROOT_DIR/figures" ]] || \
   grep -q -E 'figures/Figure|figures_source\.zip' "$ROOT_DIR/README.md"; then
    echo "ERROR manuscript figure files or links included in public repository" >&2
    fail=1
fi
[[ -s "$ROOT_DIR/docs/assets/quartet_analysis_overview.svg" ]] || {
    echo "ERROR repository overview missing" >&2
    fail=1
}

echo "PUBLIC_TAG_METADATA=LICENSE_AND_CITATION_PRESENT"

if [[ "$fail" -ne 0 ]]; then
    exit 1
fi
echo "PUBLIC_RELEASE_STATIC_AUDIT=PASS"
