#!/usr/bin/env python3
import argparse
import csv
from collections import Counter
from pathlib import Path

EXPECTED_DISPOSITION = {
    "IGV_PASS": 1595,
    "IGV_HOLD_UNCERTAIN": 17,
    "IGV_REJECT_ARTIFACT": 1,
}
EXPECTED_LAYER = {
    "PRIMARY_REFERENCE_ROBUST": 1460,
    "PRIMARY_FAMILY_RESOLVED_PRIVATE": 98,
    "EXTENSION_LINEAR_SPECIFIC": 21,
    "EXTENSION_PANGENOME_RESCUED": 16,
    "EXCLUDED_HOLD": 17,
    "EXCLUDED_ARTIFACT": 1,
}
def read_tsv(path):
    with open(path, newline="", encoding="utf-8-sig") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def read_ids(path):
    p = Path(path)
    if not p.exists():
        return set()
    return {x.strip() for x in p.read_text().splitlines() if x.strip()}


def write_tsv(path, rows, fields):
    with open(path, "w", newline="", encoding="utf-8") as handle:
        w = csv.DictWriter(handle, delimiter="\t", fieldnames=fields, extrasaction="ignore", lineterminator="\n")
        w.writeheader()
        w.writerows(rows)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--crosswalk", required=True)
    ap.add_argument("--membership", required=True)
    ap.add_argument("--shared-ids", required=True)
    ap.add_argument("--rescued-mask-ids", required=True)
    ap.add_argument("--specific-mask-ids", required=True)
    ap.add_argument("--cnv-exclusion-ids", required=True)
    ap.add_argument("--easy-ids", required=True)
    ap.add_argument("--difficult-ids", required=True)
    ap.add_argument("--extreme-ids", required=True)
    ap.add_argument("--copy-state-map", required=True)
    ap.add_argument("--family-corrections", required=True)
    ap.add_argument("--output-dir", required=True)
    a = ap.parse_args()

    crosswalk = read_tsv(a.crosswalk)
    membership = read_tsv(a.membership)
    if len(crosswalk) != 1613 or len(membership) != 1613:
        raise SystemExit(f"row contract failed: crosswalk={len(crosswalk)} membership={len(membership)}")
    cw = {r["variant_id"]: r for r in crosswalk}
    mm = {r["variant_id"]: r for r in membership}
    if len(cw) != 1613 or len(mm) != 1613 or set(cw) != set(mm):
        raise SystemExit("1613-ID identity/uniqueness contract failed")
    for vid in sorted(cw):
        if cw[vid]["final_igv_disposition"] != mm[vid]["final_igv_disposition"]:
            raise SystemExit(f"crosswalk/membership IGV mismatch: {vid}")
        parts = vid.split(":")
        r = cw[vid]
        if len(parts) != 4 or tuple(parts) != (r["chrom"], r["pos"], r["ref"], r["alt"]):
            raise SystemExit(f"variant identity mismatch: {vid}")
        if len(r["ref"]) != 1 or len(r["alt"]) != 1 or r["ref"] not in "ACGT" or r["alt"] not in "ACGT" or r["ref"] == r["alt"]:
            raise SystemExit(f"not a canonical biallelic SNV: {vid}")

    disp = Counter(r["final_igv_disposition"] for r in crosswalk)
    if dict(disp) != EXPECTED_DISPOSITION:
        raise SystemExit(f"IGV disposition contract failed: {dict(disp)}")

    shared = read_ids(a.shared_ids)
    rescued = read_ids(a.rescued_mask_ids)
    specific = read_ids(a.specific_mask_ids)
    cnv = read_ids(a.cnv_exclusion_ids)
    easy = read_ids(a.easy_ids)
    difficult = read_ids(a.difficult_ids)
    extreme = read_ids(a.extreme_ids)
    if shared & rescued or shared & specific or rescued & specific:
        raise SystemExit("candidate-level callable partition is not disjoint")

    copy_rows = read_tsv(a.copy_state_map)
    copy_map = {}
    for r in copy_rows:
        vid, state = r["variant_id"], r["copy_state"]
        if vid in copy_map and copy_map[vid] != state:
            raise SystemExit(f"multiple copy states for {vid}")
        copy_map[vid] = state

    correction_rows = read_tsv(a.family_corrections)
    explicit_corrections = {r["variant_id"] for r in correction_rows}
    if len(explicit_corrections) != len(correction_rows):
        raise SystemExit("duplicate explicit family-state correction")
    if not explicit_corrections <= set(cw):
        raise SystemExit(f"family correction IDs absent from crosswalk: {sorted(explicit_corrections-set(cw))}")

    rows = []
    for vid, r in cw.items():
        disposition = r["final_igv_disposition"]
        tier = r["truth_tier"]
        if disposition == "IGV_HOLD_UNCERTAIN":
            layer = "EXCLUDED_HOLD"
        elif disposition == "IGV_REJECT_ARTIFACT":
            layer = "EXCLUDED_ARTIFACT"
        elif tier == "TIER1_REFERENCE_ROBUST":
            layer = "PRIMARY_REFERENCE_ROBUST"
        elif tier == "PRIOR_FAMILY_DISCORDANCE_RESOLUTION":
            layer = "PRIMARY_FAMILY_RESOLVED_PRIVATE"
        elif tier == "TIER2_LINEAR_SPECIFIC":
            layer = "EXTENSION_LINEAR_SPECIFIC"
        elif tier == "TIER2_PANGENOME_RESCUED":
            layer = "EXTENSION_PANGENOME_RESCUED"
        else:
            raise SystemExit(f"unhandled tier/disposition: {vid} {tier} {disposition}")

        corrected = tier == "PRIOR_FAMILY_DISCORDANCE_RESOLUTION" or vid in explicit_corrections
        final_family_state = "FAMILY_RESOLVED_PRIVATE_IGV_PASS" if corrected and disposition == "IGV_PASS" else r["primary_family_state"]

        in_shared = vid in shared
        in_rescued = vid in rescued
        in_specific = vid in specific
        in_linear_family = in_shared or in_specific
        in_graph_family = in_shared or in_rescued
        if layer.startswith("PRIMARY_"):
            eligible = in_shared
            required_region = "SHARED"
        elif layer == "EXTENSION_LINEAR_SPECIFIC":
            eligible = in_linear_family
            required_region = "LINEAR_FAMILY"
        elif layer == "EXTENSION_PANGENOME_RESCUED":
            eligible = in_graph_family
            required_region = "GRAPH_FAMILY"
        else:
            eligible = False
            required_region = "EXCLUDED_FROM_POSITIVE_TRUTH"

        contexts = [name for name, ids in (("SMAHT_EASY", easy), ("SMAHT_DIFFICULT", difficult), ("SMAHT_EXTREME", extreme)) if vid in ids]
        if len(contexts) > 1:
            raise SystemExit(f"multiple SMaHT contexts for {vid}: {contexts}")
        context = contexts[0] if contexts else "OTHER_OR_UNANNOTATED"
        if eligible and (vid in cnv or context == "SMAHT_EXTREME"):
            raise SystemExit(f"eligible allele violates negative-exclusion contract: {vid}")

        out = dict(r)
        out.update({
            "release_layer": layer,
            "final_family_state": final_family_state,
            "family_state_correction_applied": int(corrected and disposition == "IGV_PASS"),
            "in_shared_callable": int(in_shared),
            "in_pangenome_rescued_mask": int(in_rescued),
            "in_linear_specific_mask": int(in_specific),
            "in_linear_family_callable": int(in_linear_family),
            "in_graph_family_callable": int(in_graph_family),
            "required_scoring_region": required_region,
            "scoring_eligible": int(eligible),
            "cnv_loh_exclusion_overlap": int(vid in cnv),
            "copy_state_final": copy_map.get(vid, "UNANNOTATED"),
            "smaht_context_final": context,
            "release_reason": (
                "PASS_AND_MATCHED_INDEPENDENT_CALLABLE" if eligible else
                "PASS_RELEASE_MEMBERSHIP_OUTSIDE_MATCHED_SCORING_REGION" if disposition == "IGV_PASS" else
                "IGV_HOLD_UNCERTAIN" if disposition == "IGV_HOLD_UNCERTAIN" else
                "IGV_REJECT_ARTIFACT"
            ),
        })
        rows.append(out)

    rank = {f"chr{i}": i for i in range(1, 23)}
    rank["chrX"] = 23
    rows.sort(key=lambda x: (rank[x["chrom"]], int(x["pos"]), x["ref"], x["alt"]))
    layers = Counter(r["release_layer"] for r in rows)
    if dict(layers) != EXPECTED_LAYER:
        raise SystemExit(f"release-layer contract failed: {dict(layers)}")
    corrected_n = sum(int(r["family_state_correction_applied"]) for r in rows)
    if corrected_n != 100:
        raise SystemExit(f"corrected family-state count != 100: {corrected_n}")

    outdir = Path(a.output_dir)
    outdir.mkdir(parents=True, exist_ok=True)
    fields = list(crosswalk[0]) + [
        "release_layer", "final_family_state", "family_state_correction_applied",
        "in_shared_callable", "in_pangenome_rescued_mask", "in_linear_specific_mask",
        "in_linear_family_callable", "in_graph_family_callable", "required_scoring_region",
        "scoring_eligible", "cnv_loh_exclusion_overlap", "copy_state_final",
        "smaht_context_final", "release_reason",
    ]
    write_tsv(outdir / "LCL5.final_membership_registry.GRCh38.tsv", rows, fields)

    subsets = {
        "primary.membership": [r for r in rows if r["release_layer"].startswith("PRIMARY_")],
        "primary.scoring": [r for r in rows if r["release_layer"].startswith("PRIMARY_") and int(r["scoring_eligible"])],
        "linear_specific.membership": [r for r in rows if r["release_layer"] == "EXTENSION_LINEAR_SPECIFIC"],
        "linear_specific.scoring": [r for r in rows if r["release_layer"] == "EXTENSION_LINEAR_SPECIFIC" and int(r["scoring_eligible"])],
        "pangenome_rescued.membership": [r for r in rows if r["release_layer"] == "EXTENSION_PANGENOME_RESCUED"],
        "pangenome_rescued.scoring": [r for r in rows if r["release_layer"] == "EXTENSION_PANGENOME_RESCUED" and int(r["scoring_eligible"])],
        "all_positive.membership": [r for r in rows if r["final_igv_disposition"] == "IGV_PASS"],
        "hold": [r for r in rows if r["release_layer"] == "EXCLUDED_HOLD"],
        "artifact": [r for r in rows if r["release_layer"] == "EXCLUDED_ARTIFACT"],
    }
    for label, subset in subsets.items():
        write_tsv(outdir / f"LCL5.{label}.tsv", subset, fields)
        with open(outdir / f"LCL5.{label}.ids.txt", "w") as w:
            for r in subset:
                w.write(r["variant_id"] + "\n")
        with open(outdir / f"LCL5.{label}.ref_span.bed", "w") as w:
            for r in subset:
                start = int(r["pos"]) - 1
                w.write(f'{r["chrom"]}\t{start}\t{start + len(r["ref"])}\t{r["variant_id"]}\n')

    with open(outdir / "membership_waterfall.tsv", "w") as w:
        w.write("metric\tvalue\n")
        metrics = [
            ("review_universe", 1613), ("igv_pass", 1595), ("igv_hold", 17), ("igv_artifact", 1),
            ("primary_reference_robust_membership", layers["PRIMARY_REFERENCE_ROBUST"]),
            ("primary_family_resolved_private_membership", layers["PRIMARY_FAMILY_RESOLVED_PRIVATE"]),
            ("primary_architecture_neutral_membership", len(subsets["primary.membership"])),
            ("primary_scoring_eligible", len(subsets["primary.scoring"])),
            ("linear_specific_membership", len(subsets["linear_specific.membership"])),
            ("linear_specific_scoring_eligible", len(subsets["linear_specific.scoring"])),
            ("pangenome_rescued_membership", len(subsets["pangenome_rescued.membership"])),
            ("pangenome_rescued_scoring_eligible", len(subsets["pangenome_rescued.scoring"])),
            ("all_positive_membership", len(subsets["all_positive.membership"])),
            ("family_state_corrections_applied", corrected_n),
        ]
        for k, v in metrics:
            w.write(f"{k}\t{v}\n")

    print(
        "FINAL_REGISTRY=PASS "
        f"primary_membership={len(subsets['primary.membership'])} "
        f"primary_scoring={len(subsets['primary.scoring'])} "
        f"linear_membership=21 linear_scoring={len(subsets['linear_specific.scoring'])} "
        f"pangenome_membership=16 pangenome_scoring={len(subsets['pangenome_rescued.scoring'])}"
    )


if __name__ == "__main__":
    main()
