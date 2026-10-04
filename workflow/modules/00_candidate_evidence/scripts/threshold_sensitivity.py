#!/usr/bin/env python3
from __future__ import annotations

import argparse
from collections import Counter, defaultdict
from itertools import product

from classify_candidates import platform_state, relative_scope_status
from common import load_config, read_tsv, write_tsv


PLATFORMS = ("NGS", "TGS")
TARGET_ELIGIBLE = {"TARGET_ELIGIBLE_EASY", "TARGET_ELIGIBLE_DIFFICULT"}
TARGET_PLATFORM_CONFLICT = {
    "TARGET_PLATFORM_DISCORDANT", "TARGET_PLATFORM_VAF_DISCORDANT",
}
FAMILY_PLATFORM_CONFLICT = {
    "PARENT_PLATFORM_DISCORDANT", "COTWIN_PLATFORM_DISCORDANT",
}
FAMILY_UNCERTAIN = {
    "PARENT_SUPPORTED", "PARENT_LOW_LEVEL_SUPPORTED", "PARENT_ABSENCE_UNCERTAIN",
    "COTWIN_LOW_LEVEL_SUPPORTED", "COTWIN_ABSENCE_UNCERTAIN",
    "PARENT_ALLELE_MATCH_REVIEW",
}
FAMILY_CONFLICT = FAMILY_PLATFORM_CONFLICT | FAMILY_UNCERTAIN | {
    "TWIN_SHARED_NONPARENTAL",
}


def integrate_family_state(target: str, states: list[str]) -> tuple[str, str, int]:
    """Summarize paired-lane family states without assigning release membership."""
    observed = set(states)
    strict = f"{target}_STRICT_PRIVATE"
    within = f"{target}_PRIVATE_WITHIN_SCOPE"
    if observed == {"TWIN_SHARED"}:
        return "TWIN_SHARED", "SHARED", 0
    if observed == {strict}:
        return strict, "STRICT_PRIVATE", 0
    if observed and observed <= {strict, within}:
        return within, "PRIVATE_WITHIN_SCOPE", 0
    if "LOW_LEVEL_RELATIVE_SIGNAL" in observed:
        return "LOW_LEVEL_RELATIVE_SIGNAL", "UNRESOLVED", 1
    if observed & {"PARENT_LOW_LEVEL_SIGNAL", "PARENT_IN_BENCHMARK_SCOPE", "PARENT_UNRESOLVED", "FAMILY_UNRESOLVED"}:
        return (next(iter(observed)) if len(observed) == 1 else "FAMILY_UNRESOLVED"), "UNRESOLVED", 1
    return (next(iter(observed), "FAMILY_UNRESOLVED"), "UNRESOLVED", 1)


def integer(row: dict[str, str], field: str) -> int:
    return int(float(row.get(field, "0") or 0))


def summary(row: dict[str, str], prefix: str, confidence: float) -> dict[str, int | float]:
    ref = integer(row, f"{prefix}_ref")
    alt = integer(row, f"{prefix}_alt")
    depth = ref + alt
    # Lane construction already computed exact Clopper-Pearson bounds. Reuse
    # them across the 27 scenarios instead of millions of identical beta PPFs.
    lower = float(row[f"{prefix}_lower"])
    upper = float(row[f"{prefix}_upper"])
    return {
        "ref": ref, "alt": alt, "depth": depth,
        "vaf": alt / depth if depth else 0.0,
        "lower": lower, "upper": upper,
    }


def reclassify(row: dict[str, str], config: dict, present: float,
               absent: float, max_delta: float) -> tuple[str, str]:
    thresholds = config["thresholds"]
    parents = config["project"]["parents"]
    min_depth = {"NGS": int(thresholds["min_depth_ngs"]),
                 "TGS": int(thresholds["min_depth_tgs"])}
    min_alt = int(thresholds["min_alt_per_platform"])
    target_lower = float(thresholds["platform_lower_ci_easy"])
    family_lower = float(thresholds["family_platform_lower_ci"])
    screen = float(thresholds["screen_upper_ci"])
    vaf_max = float(thresholds["primary_vaf_max"])

    if row["type"] != "SNV":
        return "OUT_OF_SCOPE", "NOT_EVALUATED"
    if row["context"] == "EXTREME":
        return "EXTREME_UNBENCHMARKABLE", "NOT_EVALUATED"
    if integer(row, "target_germline"):
        return "TARGET_GERMLINE", "NOT_EVALUATED"
    if integer(row, "cotwin_germline"):
        return "COTWIN_GERMLINE", "NOT_EVALUATED"
    if integer(row, "near_germline_indel"):
        return "GERMLINE_INDEL_NEARBY", "NOT_EVALUATED"

    target = {p: summary(row, f"target_{p.lower()}95", 0.95) for p in PLATFORMS}
    target_pool = summary(row, "target_pool99", 0.99)
    target_states = {
        p: platform_state(target[p], min_depth[p], min_alt, target_lower)
        for p in PLATFORMS
    }
    if any(target[p]["depth"] < min_depth[p] for p in PLATFORMS):
        return "TARGET_LOW_COVERAGE", "NOT_EVALUATED"
    if target_pool["upper"] <= screen:
        return "TARGET_REFERENCE_LIKE", "NOT_EVALUATED"
    if target_pool["lower"] < present:
        return "TARGET_VAF_AMBIGUOUS", "NOT_EVALUATED"
    if target_pool["vaf"] > vaf_max:
        return "HIGH_VAF_REVIEW", "NOT_EVALUATED"
    if set(target_states.values()) != {"SUPPORTED"}:
        return "TARGET_PLATFORM_DISCORDANT", "NOT_EVALUATED"
    if abs(float(target["NGS"]["vaf"]) - float(target["TGS"]["vaf"])) > max_delta:
        return "TARGET_PLATFORM_VAF_DISCORDANT", "NOT_EVALUATED"
    if any(integer(row, f"{parent}_germline") for parent in parents):
        return "PARENT_ALLELE_MATCH_REVIEW", "NOT_EVALUATED"

    if integer(row, "is_homopolymer") and row["context"] != "EASY":
        return "DIFFICULT_HOMOPOLYMER", "NOT_EVALUATED"
    if row["context"] == "EASY":
        target_class = "TARGET_ELIGIBLE_EASY"
    elif row["context"] == "DIFFICULT":
        tgs = target["TGS"]
        if tgs["alt"] >= min_alt and tgs["lower"] >= float(
            thresholds["tgs_lower_ci_difficult"]
        ):
            target_class = "TARGET_ELIGIBLE_DIFFICULT"
        else:
            return "DIFFICULT_WEAK_HIFI", "NOT_EVALUATED"
    else:
        return "CONTEXT_UNAVAILABLE", "NOT_EVALUATED"

    family = [row["cotwin"], *parents]
    status = {}
    for sample in family:
        prefix = "cotwin" if sample == row["cotwin"] else sample
        per_platform = {
            p: summary(row, f"{prefix}_{p.lower()}95", 0.95) for p in PLATFORMS
        }
        pooled = summary(row, f"{prefix}_pool99", 0.99)
        states = {
            p: platform_state(per_platform[p], min_depth[p], min_alt, family_lower)
            for p in PLATFORMS
        }
        status[sample] = relative_scope_status(
            states, per_platform, pooled, absent, present, max_delta
        )
    parent_values = {status[parent] for parent in parents}
    if not parent_values <= {"STRICT_NEGATIVE", "BELOW_BENCHMARK_SCOPE"}:
        if "PRESENT_IN_BENCHMARK_SCOPE" in parent_values:
            family_state = "PARENT_IN_BENCHMARK_SCOPE"
        elif parent_values & {"LOW_LEVEL_BOTH_PLATFORMS", "LOW_LEVEL_SINGLE_PLATFORM"}:
            family_state = "PARENT_LOW_LEVEL_SIGNAL"
        else:
            family_state = "PARENT_UNRESOLVED"
        return target_class, family_state

    cotwin = status[row["cotwin"]]
    if cotwin == "PRESENT_IN_BENCHMARK_SCOPE":
        family_state = "TWIN_SHARED"
    elif cotwin == "STRICT_NEGATIVE":
        family_state = f"{row['target']}_STRICT_PRIVATE"
    elif cotwin == "BELOW_BENCHMARK_SCOPE":
        family_state = f"{row['target']}_PRIVATE_WITHIN_SCOPE"
    elif cotwin in {"LOW_LEVEL_BOTH_PLATFORMS", "LOW_LEVEL_SINGLE_PLATFORM"}:
        family_state = "LOW_LEVEL_RELATIVE_SIGNAL"
    else:
        family_state = "FAMILY_UNRESOLVED"
    return target_class, family_state


def tier(linear: str, graph: str) -> str:
    lp, gp = linear in TARGET_ELIGIBLE, graph in TARGET_ELIGIBLE
    if lp and gp:
        return "TIER1_REFERENCE_ROBUST"
    if gp:
        return "TIER2_PANGENOME_RESCUED"
    if lp:
        return "TIER2_LINEAR_SPECIFIC"
    if {linear, graph} & FAMILY_PLATFORM_CONFLICT:
        return "PLATFORM_DISCORDANT_UNRESOLVED"
    if {linear, graph} & TARGET_PLATFORM_CONFLICT:
        return "TARGET_PLATFORM_DISCORDANT_UNRESOLVED"
    if {linear, graph} & FAMILY_UNCERTAIN:
        return "FAMILY_UNCERTAIN"
    if linear != graph:
        return "REFERENCE_DISCORDANT_UNRESOLVED"
    return "NOT_TRUTH"


def main() -> None:
    parser = argparse.ArgumentParser(
        description="Recompute lane/tier membership over a pre-registered threshold grid"
    )
    parser.add_argument("--config", required=True)
    parser.add_argument("--lane-decisions", required=True)
    parser.add_argument("--output", required=True)
    args = parser.parse_args()

    config = load_config(args.config)
    settings = config["vaf_analysis"]
    source = read_tsv(args.lane_decisions)
    by_key = defaultdict(dict)
    for row in source:
        by_key[(row["variant_id"], row["target"])][row["lane"]] = row

    output = []
    for present, absent, delta in product(
        settings["sensitivity_present_lower_ci"],
        settings["sensitivity_absent_upper_ci"],
        settings["sensitivity_vaf_delta"],
    ):
        counts = Counter()
        for (variant_id, target), lanes in by_key.items():
            if set(lanes) != {"linear", "pangenome_cpc1hprc1"}:
                raise RuntimeError(f"incomplete formal lanes at {target}:{variant_id}")
            lc, lf = reclassify(
                lanes["linear"], config, float(present), float(absent), float(delta)
            )
            gc, gf = reclassify(
                lanes["pangenome_cpc1hprc1"], config,
                float(present), float(absent), float(delta)
            )
            integrated_tier = tier(lc, gc)
            counts[(target, integrated_tier)] += 1
            family_state, private_status, resolution = integrate_family_state(
                target, [state for eligible, state in (
                    (lc in TARGET_ELIGIBLE, lf), (gc in TARGET_ELIGIBLE, gf)
                ) if eligible]
            )
            if integrated_tier.startswith("TIER"):
                counts[(target, f"FAMILY::{private_status}")] += 1
                if resolution:
                    counts[(target, "FAMILY::RESOLUTION_REQUIRED")] += 1
        for target in config["project"]["children"]:
            target_counts = {name: count for (sample, name), count in counts.items() if sample == target}
            output.append({
                "target": target,
                "present_lower99": present,
                "absent_upper99": absent,
                "max_ngs_hifi_vaf_delta": delta,
                "tier1_reference_robust": target_counts.get("TIER1_REFERENCE_ROBUST", 0),
                "tier2_pangenome_rescued": target_counts.get("TIER2_PANGENOME_RESCUED", 0),
                "tier2_linear_specific": target_counts.get("TIER2_LINEAR_SPECIFIC", 0),
                "strict_private": target_counts.get("FAMILY::STRICT_PRIVATE", 0),
                "private_within_scope": target_counts.get("FAMILY::PRIVATE_WITHIN_SCOPE", 0),
                "twin_shared": target_counts.get("FAMILY::SHARED", 0),
                "family_resolution_required": target_counts.get(
                    "FAMILY::RESOLUTION_REQUIRED", 0
                ),
                "family_platform_discordant_unresolved": target_counts.get(
                    "PLATFORM_DISCORDANT_UNRESOLVED", 0
                ),
                "target_platform_discordant_unresolved": target_counts.get(
                    "TARGET_PLATFORM_DISCORDANT_UNRESOLVED", 0
                ),
                "family_uncertain": target_counts.get("FAMILY_UNCERTAIN", 0),
                "reference_discordant_unresolved": target_counts.get("REFERENCE_DISCORDANT_UNRESOLVED", 0),
                "not_truth": target_counts.get("NOT_TRUTH", 0),
            })
    write_tsv(args.output, output, list(output[0]) if output else [])
    print(f"threshold sensitivity scenarios: {len(output)}")


if __name__ == "__main__":
    main()
