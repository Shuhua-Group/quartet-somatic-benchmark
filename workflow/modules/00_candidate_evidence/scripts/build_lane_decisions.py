#!/usr/bin/env python3
from __future__ import annotations

import argparse
import csv
from collections import defaultdict
from pathlib import Path
from typing import Any

from classify_candidates import (GermlineIndex, RegionIndex, ci_summary,
                                 fmt, platform_state, relative_scope_status)
from common import load_config, open_text, variant_type_in_scope


PLATFORMS = ("NGS", "TGS")
TARGET_ELIGIBLE_CLASSES = {"TARGET_ELIGIBLE_EASY", "TARGET_ELIGIBLE_DIFFICULT"}


def add_summary(row: dict[str, Any], prefix: str,
                summary: dict[str, float | int], state: str = "") -> None:
    row[f"{prefix}_ref"] = int(summary["ref"])
    row[f"{prefix}_alt"] = int(summary["alt"])
    row[f"{prefix}_depth"] = int(summary["depth"])
    row[f"{prefix}_vaf"] = fmt(float(summary["vaf"]))
    row[f"{prefix}_lower"] = fmt(float(summary["lower"]))
    row[f"{prefix}_upper"] = fmt(float(summary["upper"]))
    if state:
        row[f"{prefix}_state"] = state


def strand_status(rows: list[dict[str, Any]]) -> str:
    alt_fwd = sum(int(x["alt_fwd"]) for x in rows)
    alt_rev = sum(int(x["alt_rev"]) for x in rows)
    if alt_fwd > 0 and alt_rev > 0:
        return "BIDIRECTIONAL"
    if alt_fwd + alt_rev == 0:
        return "NO_ALT"
    return "ONE_STRAND"


def main() -> None:
    parser = argparse.ArgumentParser(
        description="Evaluate independent NGS+HiFi evidence within pre-registered reference lanes"
    )
    parser.add_argument("--config", required=True)
    parser.add_argument("--evidence", required=True)
    parser.add_argument("--provenance", required=True)
    parser.add_argument("--coordinate", default="GRCh38")
    parser.add_argument("--output", required=True)
    args = parser.parse_args()

    config = load_config(args.config)
    children = config["project"]["children"]
    parents = config["project"]["parents"]
    thresholds = config["thresholds"]
    pooled_conf = float(thresholds["pooled_confidence"])
    platform_conf = float(thresholds["platform_confidence"])
    present = float(thresholds["benchmark_scope_lower_ci"])
    strict_negative = float(thresholds["strict_negative_upper_ci"])
    if not 0 < strict_negative < present < 1:
        raise ValueError("requires 0 < strict-negative boundary < benchmark boundary < 1")
    screen = float(thresholds["screen_upper_ci"])
    vaf_max = float(thresholds["primary_vaf_max"])
    min_alt = int(thresholds["min_alt_per_platform"])
    min_depth = {"NGS": int(thresholds["min_depth_ngs"]),
                 "TGS": int(thresholds["min_depth_tgs"])}
    family_lower = float(thresholds["family_platform_lower_ci"])
    target_lower = float(thresholds["platform_lower_ci_easy"])
    max_delta = float(thresholds["max_cross_platform_vaf_delta"])

    lanes = {
        lane_id: lane for lane_id, lane in config["evidence_lanes"][args.coordinate].items()
        if lane.get("formal_lane", False)
    }
    if not lanes:
        raise ValueError(f"no formal evidence lanes configured for {args.coordinate}")
    for lane_id, lane in lanes.items():
        if not lane.get("ngs_reference_arm") or not lane.get("tgs_reference_arm"):
            raise ValueError(f"formal lane lacks both platform arms: {lane_id}")

    resources = config["resources"]
    easy = RegionIndex(resources.get("easy_to_map_bed", ""))
    difficult = RegionIndex(resources.get("difficult_bed", ""))
    extreme = RegionIndex(resources.get("extreme_bed", ""))
    homopolymer = RegionIndex(resources.get("homopolymer_bed", ""))
    copy_masks = {}
    for sample in children:
        configured = resources.get("copy_state_masks", {}).get(sample, {})
        copy_masks[sample] = {
            "cnv": RegionIndex(configured.get("cnv_bed", "")),
            "loh": RegionIndex(configured.get("loh_bed", "")),
        }
    germline_paths = resources.get("germline_truth_vcfs", {})
    germlines = {sample: GermlineIndex(path) for sample, path in germline_paths.items()}
    empty_germline = GermlineIndex("")

    evidence: dict[str, list[dict[str, Any]]] = defaultdict(list)
    with open_text(args.evidence, "rt") as handle:
        for raw in csv.DictReader(handle, delimiter="\t"):
            if raw["reference_space"] != args.coordinate:
                continue
            for key in ("ref_count", "alt_count", "other_count", "usable_depth",
                        "allelic_depth", "alt_fwd", "alt_rev"):
                raw[key] = int(raw[key])
            evidence[raw["variant_id"]].append(raw)

    provenance: dict[str, list[dict[str, str]]] = defaultdict(list)
    with open_text(args.provenance, "rt") as handle:
        for raw in csv.DictReader(handle, delimiter="\t"):
            if raw["reference_space"] == args.coordinate:
                provenance[raw["variant_id"]].append(raw)

    all_samples = [*children, *parents]
    Path(args.output).parent.mkdir(parents=True, exist_ok=True)
    out_handle = open_text(args.output, "wt")
    writer: csv.DictWriter | None = None
    counts: dict[tuple[str, str, str], int] = defaultdict(int)
    for variant_id, all_rows in evidence.items():
        first = all_rows[0]
        chrom, pos, ref, alt = first["chrom"], int(first["pos"]), first["ref"], first["alt"]
        is_easy = easy.contains(chrom, pos)
        is_difficult = difficult.contains(chrom, pos)
        is_extreme = extreme.contains(chrom, pos)
        is_homopolymer = homopolymer.contains(chrom, pos)
        context = ("EASY" if is_easy else "DIFFICULT" if is_difficult else
                   "EXTREME" if is_extreme else "UNKNOWN")
        germline = {
            sample: germlines.get(sample, empty_germline).query(chrom, pos, ref, alt)
            for sample in all_samples
        }

        for target in children:
            cotwin = children[1] if target == children[0] else children[0]
            target_masks = copy_masks[target]
            copy_resources_complete = (
                target_masks["cnv"].available and target_masks["loh"].available
            )
            in_cnv = target_masks["cnv"].contains(chrom, pos)
            in_loh = target_masks["loh"].contains(chrom, pos)
            if not copy_resources_complete:
                copy_state = "UNASSESSED"
            elif in_cnv and in_loh:
                copy_state = "CNV_AND_LOH"
            elif in_cnv:
                copy_state = "CNV"
            elif in_loh:
                copy_state = "LOH"
            else:
                copy_state = "COPY_NEUTRAL_NO_LOH"
            for lane_id, lane in lanes.items():
                selected = [
                    row for row in all_rows
                    if ((row["platform"] == "NGS" and
                         row["reference_arm"] == lane["ngs_reference_arm"]) or
                        (row["platform"] == "TGS" and
                         row["reference_arm"] == lane["tgs_reference_arm"]))
                ]
                by_sample_platform: dict[tuple[str, str], list[dict[str, Any]]] = defaultdict(list)
                for item in selected:
                    by_sample_platform[(item["sample"], item["platform"])].append(item)
                duplicated = [key for key, values in by_sample_platform.items() if len(values) > 1]
                if duplicated:
                    raise RuntimeError(
                        f"lane {lane_id} double-counts an evidence unit at {variant_id}: {duplicated}"
                    )
                missing = [
                    f"{sample}:{platform}" for sample in all_samples for platform in PLATFORMS
                    if not by_sample_platform.get((sample, platform))
                ]
                if missing:
                    raise RuntimeError(
                        f"formal lane {lane_id} lacks evidence at {variant_id}: {','.join(missing)}"
                    )

                summaries = {
                    sample: {
                        platform: ci_summary(
                            by_sample_platform[(sample, platform)], platform_conf
                        ) for platform in PLATFORMS
                    } for sample in all_samples
                }
                pooled = {
                    sample: ci_summary(
                        [item for item in selected if item["sample"] == sample], pooled_conf
                    ) for sample in all_samples
                }
                states = {
                    sample: {
                        platform: platform_state(
                            summaries[sample][platform], min_depth[platform], min_alt,
                            target_lower if sample == target else family_lower,
                        ) for platform in PLATFORMS
                    } for sample in all_samples
                }
                relative_status = {
                    sample: relative_scope_status(
                        states[sample], summaries[sample], pooled[sample],
                        strict_negative, present, max_delta,
                    ) for sample in [cotwin, *parents]
                }
                target_strands = {
                    platform: strand_status(by_sample_platform[(target, platform)])
                    for platform in PLATFORMS
                }

                identity_status = {
                    sample: {
                        platform: by_sample_platform[(sample, platform)][0].get(
                            "identity_correction_status", "NOT_ANNOTATED"
                        )
                        for platform in PLATFORMS
                    }
                    for sample in all_samples
                }
                excluded_units = {
                    sample: {
                        platform: int(by_sample_platform[(sample, platform)][0].get(
                            "excluded_unit_count", "0"
                        ) or 0)
                        for platform in PLATFORMS
                    }
                    for sample in all_samples
                }

                classification = "UNRESOLVED"
                reason = ""
                sample_truth_eligible = 0
                family_state_lane = "NOT_EVALUATED"
                family_resolution_required = 0
                strict_private = 0
                private_within_scope = 0
                private_pass = 0
                target_germline = germline[target][0]
                cotwin_germline = germline[cotwin][0]
                parent_germline = {sample: germline[sample][0] for sample in parents}
                near_germline_indel = any(value[1] for value in germline.values())
                target_pool = pooled[target]
                target_platform = summaries[target]
                target_states = states[target]
                vaf_analysis_floor = min(float(x) for x in config["vaf_analysis"]["sensitivity_present_lower_ci"])
                vaf_analysis_eligible = int(
                    variant_type_in_scope(first["type"], config)
                    and not is_extreme and not target_germline and not near_germline_indel
                    and all(target_platform[p]["depth"] >= min_depth[p] for p in PLATFORMS)
                    and set(target_states.values()) == {"SUPPORTED"}
                    and target_pool["lower"] >= vaf_analysis_floor
                    and target_pool["vaf"] <= vaf_max
                )

                # Axis 1: sample truth eligibility.  This is evaluated from the
                # target and parental germline contract only.  Co-twin low-level
                # evidence never vetoes an otherwise valid target call.
                if not variant_type_in_scope(first["type"], config):
                    classification, reason = "OUT_OF_SCOPE", "variant type is outside formal scope"
                elif is_extreme:
                    classification, reason = "EXTREME_UNBENCHMARKABLE", "SMaHT extreme region"
                elif target_germline:
                    classification, reason = "TARGET_GERMLINE", "exact target germline truth match"
                elif cotwin_germline:
                    classification, reason = "COTWIN_GERMLINE", "exact co-twin germline truth match"
                elif near_germline_indel:
                    classification, reason = "GERMLINE_INDEL_NEARBY", "nearby germline indel"
                elif any(parent_germline.values()):
                    classification, reason = "PARENT_ALLELE_MATCH_REVIEW", "allele matches parental germline truth"
                elif any(target_platform[p]["depth"] < min_depth[p] for p in PLATFORMS):
                    classification, reason = "TARGET_LOW_COVERAGE", "target platform depth below minimum"
                elif target_pool["upper"] <= screen:
                    classification, reason = "TARGET_REFERENCE_LIKE", "target upper99 is below screen"
                elif target_pool["lower"] < present:
                    classification, reason = "TARGET_VAF_AMBIGUOUS", "target lower99 is below primary scope"
                elif target_pool["vaf"] > vaf_max:
                    classification, reason = "HIGH_VAF_REVIEW", "target VAF exceeds subclonal scope"
                elif set(target_states.values()) != {"SUPPORTED"}:
                    classification, reason = "TARGET_PLATFORM_DISCORDANT", "target lacks support on both platforms"
                elif abs(float(target_platform["NGS"]["vaf"]) -
                         float(target_platform["TGS"]["vaf"])) > max_delta:
                    classification, reason = "TARGET_PLATFORM_VAF_DISCORDANT", "target platform VAF difference exceeds boundary"
                elif is_homopolymer and not is_easy:
                    classification, reason = "DIFFICULT_HOMOPOLYMER", "difficult-region homopolymer"
                elif is_easy:
                    classification = "TARGET_ELIGIBLE_EASY"
                    reason = "target independently passes the 5--30% easy-region truth contract"
                    sample_truth_eligible = 1
                elif is_difficult:
                    tgs = target_platform["TGS"]
                    if tgs["alt"] >= min_alt and tgs["lower"] >= float(thresholds["tgs_lower_ci_difficult"]):
                        classification = "TARGET_ELIGIBLE_DIFFICULT"
                        reason = "target independently passes the difficult-region HiFi contract"
                        sample_truth_eligible = 1
                    else:
                        classification, reason = "DIFFICULT_WEAK_HIFI", "difficult region lacks decisive HiFi support"
                else:
                    classification, reason = "CONTEXT_UNAVAILABLE", "outside configured easy/difficult context"

                # Axis 2: family state.  The co-twin is a second benchmark
                # target, not a normal.  The 2% rule defines only a strict
                # private subset; upper99 <5% is private within benchmark
                # scope.  Low-level or unresolved relative evidence is kept as
                # an explicit resolution state without erasing target truth
                # eligibility.
                if sample_truth_eligible:
                    parent_values = {relative_status[parent] for parent in parents}
                    parent_clear = parent_values <= {
                        "STRICT_NEGATIVE", "BELOW_BENCHMARK_SCOPE"
                    }
                    parent_low_signal = bool(parent_values & {
                        "LOW_LEVEL_BOTH_PLATFORMS", "LOW_LEVEL_SINGLE_PLATFORM"
                    })
                    parent_positive = "PRESENT_IN_BENCHMARK_SCOPE" in parent_values
                    parent_unresolved = bool(parent_values & {
                        "PLATFORM_DISCORDANT", "PLATFORM_VAF_DISCORDANT",
                        "LOW_COVERAGE_UNRESOLVED", "SCOPE_UNRESOLVED",
                    })
                    cotwin_state = relative_status[cotwin]
                    if parent_positive:
                        family_state_lane = "PARENT_IN_BENCHMARK_SCOPE"
                        family_resolution_required = 1
                    elif parent_low_signal:
                        family_state_lane = "PARENT_LOW_LEVEL_SIGNAL"
                        family_resolution_required = 1
                    elif parent_unresolved or not parent_clear:
                        family_state_lane = "PARENT_UNRESOLVED"
                        family_resolution_required = 1
                    elif cotwin_state == "PRESENT_IN_BENCHMARK_SCOPE":
                        family_state_lane = "TWIN_SHARED"
                    elif cotwin_state == "STRICT_NEGATIVE":
                        family_state_lane = f"{target}_STRICT_PRIVATE"
                        strict_private = 1
                        private_within_scope = 1
                        private_pass = 1
                    elif cotwin_state == "BELOW_BENCHMARK_SCOPE":
                        family_state_lane = f"{target}_PRIVATE_WITHIN_SCOPE"
                        private_within_scope = 1
                        private_pass = 1
                    elif cotwin_state in {
                        "LOW_LEVEL_BOTH_PLATFORMS", "LOW_LEVEL_SINGLE_PLATFORM"
                    }:
                        family_state_lane = "LOW_LEVEL_RELATIVE_SIGNAL"
                        family_resolution_required = 1
                    else:
                        family_state_lane = "FAMILY_UNRESOLVED"
                        family_resolution_required = 1

                # Axis 3: sample-specific benchmark BED state.  A target truth
                # candidate is a positive locus.  A non-truth candidate remains
                # a confident negative only at upper99 <=2% (or when it is a
                # known germline allele); the 2--5% gray zone is excluded.
                if sample_truth_eligible:
                    benchmark_bed_state = "POSITIVE_SCOPE"
                elif classification == "TARGET_GERMLINE":
                    benchmark_bed_state = "KNOWN_GERMLINE_NONSOMATIC"
                elif float(target_pool["upper"]) <= strict_negative:
                    benchmark_bed_state = "CONFIDENT_NEGATIVE"
                else:
                    benchmark_bed_state = "EXCLUDE_AMBIGUOUS"

                lane_calls = [
                    row for row in provenance.get(variant_id, [])
                    if row["target_sample"] == target and row["reference_arm"] in {
                        lane["ngs_reference_arm"], lane["tgs_reference_arm"]
                    }
                ]
                technical_flags = [
                    f"TARGET_{platform}_ONE_STRAND"
                    for platform in PLATFORMS if target_strands[platform] == "ONE_STRAND"
                ]
                result: dict[str, Any] = {
                    "variant_id": variant_id, "target": target, "cotwin": cotwin,
                    "chrom": chrom, "pos": pos, "ref": ref, "alt": alt,
                    "type": first["type"], "lane": lane_id,
                    "lane_label": lane["label"], "architecture": lane["architecture"],
                    "context": context, "classification": classification,
                    "is_homopolymer": int(is_homopolymer),
                    "copy_state": copy_state,
                    "copy_state_resources_complete": int(copy_resources_complete),
                    "in_cnv": int(in_cnv), "in_loh": int(in_loh),
                    # VAF 5--30% is interpreted as subclonal only in a
                    # documented copy-neutral, non-LOH segment.  The truth
                    # decision itself remains evidence-based and does not use
                    # this interpretive flag.
                    "subclonal_interpretation_eligible": int(
                        copy_state == "COPY_NEUTRAL_NO_LOH"
                    ),
                    "sample_truth_eligible": sample_truth_eligible,
                    "family_state_lane": family_state_lane,
                    "family_resolution_required": family_resolution_required,
                    "strict_private": strict_private,
                    "private_within_scope": private_within_scope,
                    "benchmark_bed_state": benchmark_bed_state,
                    "private_pass": private_pass, "reason": reason,
                    "vaf_analysis_eligible": vaf_analysis_eligible,
                    "target_germline": int(target_germline),
                    "cotwin_germline": int(cotwin_germline),
                    f"{parents[0]}_germline": int(parent_germline[parents[0]]),
                    f"{parents[1]}_germline": int(parent_germline[parents[1]]),
                    "near_germline_indel": int(near_germline_indel),
                    "target_ngs_strand": target_strands["NGS"],
                    "target_tgs_strand": target_strands["TGS"],
                    "technical_flags": ",".join(technical_flags),
                    "target_ngs_median_mq": by_sample_platform[(target, "NGS")][0]["median_mq"],
                    "target_ngs_median_bq": by_sample_platform[(target, "NGS")][0]["median_bq"],
                    "target_tgs_median_mq": by_sample_platform[(target, "TGS")][0]["median_mq"],
                    "target_tgs_median_bq": by_sample_platform[(target, "TGS")][0]["median_bq"],
                    "target_platform_vaf_delta": fmt(abs(
                        float(target_platform["NGS"]["vaf"]) -
                        float(target_platform["TGS"]["vaf"])
                    )),
                    "target_ngs_identity_correction_status": identity_status[target]["NGS"],
                    "target_ngs_excluded_unit_count": excluded_units[target]["NGS"],
                    "cotwin_ngs_identity_correction_status": identity_status[cotwin]["NGS"],
                    "cotwin_ngs_excluded_unit_count": excluded_units[cotwin]["NGS"],
                    "cotwin_status": relative_status[cotwin],
                    f"{parents[0]}_status": relative_status[parents[0]],
                    f"{parents[1]}_status": relative_status[parents[1]],
                    "called_datasets": ",".join(sorted({x["dataset_id"] for x in lane_calls})),
                    "pass_called_datasets": ",".join(sorted({x["dataset_id"] for x in lane_calls if x["pass"] == "1"})),
                    "pass_discovery_datasets": ",".join(sorted({
                        x["dataset_id"] for x in lane_calls
                        if x["pass"] == "1" and x.get("role") == "discovery"
                    })),
                }
                add_summary(result, "target_pool99", pooled[target])
                add_summary(result, "target_ngs95", summaries[target]["NGS"], states[target]["NGS"])
                add_summary(result, "target_tgs95", summaries[target]["TGS"], states[target]["TGS"])
                add_summary(result, "cotwin_pool99", pooled[cotwin])
                add_summary(result, "cotwin_ngs95", summaries[cotwin]["NGS"], states[cotwin]["NGS"])
                add_summary(result, "cotwin_tgs95", summaries[cotwin]["TGS"], states[cotwin]["TGS"])
                for parent in parents:
                    add_summary(result, f"{parent}_pool99", pooled[parent])
                    add_summary(result, f"{parent}_ngs95", summaries[parent]["NGS"], states[parent]["NGS"])
                    add_summary(result, f"{parent}_tgs95", summaries[parent]["TGS"], states[parent]["TGS"])
                if writer is None:
                    writer = csv.DictWriter(
                        out_handle, delimiter="\t", fieldnames=list(result),
                        lineterminator="\n", extrasaction="ignore",
                    )
                    writer.writeheader()
                writer.writerow(result)
                counts[(result["target"], result["lane"], result["classification"])] += 1

    out_handle.close()
    for key in sorted(counts):
        print("\t".join(key), counts[key])


if __name__ == "__main__":
    main()
