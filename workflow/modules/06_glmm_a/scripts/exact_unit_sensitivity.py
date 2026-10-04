#!/usr/bin/env python3
import argparse
import csv
import gzip
import itertools
import math
import os
import statistics


def open_text(path):
    return gzip.open(path, "rt") if path.endswith(".gz") else open(path)


def exact_signflip(values):
    observed = statistics.mean(values)
    extreme = 0
    total = 1 << len(values)
    threshold = abs(observed) - 1e-15
    for mask in range(total):
        statistic = sum(
            value if (mask >> index) & 1 else -value
            for index, value in enumerate(values)
        ) / len(values)
        extreme += abs(statistic) >= threshold
    return observed, extreme / total, total


def exact_group_permutation(values, labels, positive_label):
    positive_count = sum(label == positive_label for label in labels)
    indices = range(len(values))
    observed_positive = [
        value for value, label in zip(values, labels) if label == positive_label
    ]
    observed_negative = [
        value for value, label in zip(values, labels) if label != positive_label
    ]
    observed = statistics.mean(observed_positive) - statistics.mean(observed_negative)
    threshold = abs(observed) - 1e-15
    extreme = 0
    total = 0
    all_indices = set(indices)
    for selected_tuple in itertools.combinations(indices, positive_count):
        selected = set(selected_tuple)
        complement = all_indices - selected
        statistic = statistics.mean(values[index] for index in selected) - statistics.mean(
            values[index] for index in complement
        )
        extreme += abs(statistic) >= threshold
        total += 1
    return observed, extreme / total, total


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--input", required=True)
    parser.add_argument("--output", required=True)
    parser.add_argument("--copy-state", default="")
    args = parser.parse_args()

    required = {
        "variant_id",
        "target",
        "platform",
        "lane",
        "molecular_unit",
        "alt_count",
        "ref_count",
        "counter_status",
        "vaf_pair_eligible",
    }
    observations = {}
    platforms = {}
    retained_rows = 0

    with open_text(args.input) as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        missing = required - set(reader.fieldnames or [])
        if args.copy_state and "copy_state" not in set(reader.fieldnames or []):
            missing.add("copy_state")
        if missing:
            raise SystemExit("ERROR missing columns: " + ",".join(sorted(missing)))
        for row in reader:
            if args.copy_state and row["copy_state"] != args.copy_state:
                continue
            if not (
                row["target"] == "LCL5"
                and row["counter_status"] == "OK"
                and row["vaf_pair_eligible"] == "1"
            ):
                continue
            alt_count = int(row["alt_count"])
            ref_count = int(row["ref_count"])
            depth = alt_count + ref_count
            if depth <= 0:
                continue
            unit = row["molecular_unit"]
            platform = row["platform"]
            if unit in platforms and platforms[unit] != platform:
                raise SystemExit(f"ERROR molecular unit spans platforms: {unit}")
            platforms[unit] = platform
            key = (row["variant_id"], unit, row["lane"])
            if key in observations:
                raise SystemExit("ERROR duplicate variant/unit/lane: " + "|".join(key))
            observations[key] = (alt_count, ref_count)
            retained_rows += 1

    lanes = sorted({key[2] for key in observations})
    if "linear" not in lanes or len(lanes) != 2:
        raise SystemExit(f"ERROR expected linear plus one comparison lane, observed={lanes}")
    linear_lane = "linear"
    graph_lane = next(lane for lane in lanes if lane != linear_lane)

    pair_keys = sorted({(variant, unit) for variant, unit, _ in observations})
    per_unit = {unit: [] for unit in platforms}
    incomplete_pairs = 0
    for variant, unit in pair_keys:
        linear = observations.get((variant, unit, linear_lane))
        graph = observations.get((variant, unit, graph_lane))
        if linear is None or graph is None:
            incomplete_pairs += 1
            continue
        linear_depth = sum(linear)
        graph_depth = sum(graph)
        linear_vaf = linear[0] / linear_depth
        graph_vaf = graph[0] / graph_depth
        per_unit[unit].append(
            (linear[0], linear_depth, graph[0], graph_depth, linear_vaf, graph_vaf)
        )

    unit_rows = []
    for unit in sorted(per_unit):
        pairs = per_unit[unit]
        if not pairs:
            raise SystemExit(f"ERROR zero complete pairs for unit: {unit}")
        deltas = [row[5] - row[4] for row in pairs]
        linear_weighted_vaf = sum(row[0] for row in pairs) / sum(row[1] for row in pairs)
        graph_weighted_vaf = sum(row[2] for row in pairs) / sum(row[3] for row in pairs)
        unit_rows.append(
            {
                "molecular_unit": unit,
                "platform": platforms[unit],
                "n_complete_variant_pairs": len(pairs),
                "mean_linear_vaf": statistics.mean(row[4] for row in pairs),
                "mean_graph_vaf": statistics.mean(row[5] for row in pairs),
                "mean_site_delta_graph_minus_linear": statistics.mean(deltas),
                "median_site_delta_graph_minus_linear": statistics.median(deltas),
                "weighted_linear_vaf": linear_weighted_vaf,
                "weighted_graph_vaf": graph_weighted_vaf,
                "weighted_delta_graph_minus_linear": graph_weighted_vaf
                - linear_weighted_vaf,
                "mean_pair_vaf": statistics.mean(
                    (row[4] + row[5]) / 2 for row in pairs
                ),
            }
        )

    platform_counts = {}
    for row in unit_rows:
        platform_counts[row["platform"]] = platform_counts.get(row["platform"], 0) + 1
    if set(platform_counts) != {"NGS", "TGS"}:
        raise SystemExit(f"ERROR expected NGS and TGS units: {platform_counts}")

    lane_values = [row["mean_site_delta_graph_minus_linear"] for row in unit_rows]
    labels = [row["platform"] for row in unit_rows]
    platform_values = [row["mean_pair_vaf"] for row in unit_rows]
    lane_estimate, lane_p, lane_permutations = exact_signflip(lane_values)
    interaction_estimate, interaction_p, interaction_permutations = exact_group_permutation(
        lane_values, labels, "NGS"
    )
    platform_estimate, platform_p, platform_permutations = exact_group_permutation(
        platform_values, labels, "TGS"
    )

    os.makedirs(args.output, exist_ok=True)
    unit_path = os.path.join(args.output, "unit_paired_vaf.tsv")
    with open(unit_path, "w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(unit_rows[0]), delimiter="\t")
        writer.writeheader()
        writer.writerows(unit_rows)

    tests = [
        {
            "test": "lane_overall_exact_unit_signflip",
            "estimate": lane_estimate,
            "estimate_definition": "mean_unit_graph_minus_linear_vaf",
            "n_units": len(unit_rows),
            "exact_permutations": lane_permutations,
            "p_two_sided": lane_p,
        },
        {
            "test": "platform_by_lane_exact_unit_permutation",
            "estimate": interaction_estimate,
            "estimate_definition": "NGS_minus_TGS_mean_lane_delta",
            "n_units": len(unit_rows),
            "exact_permutations": interaction_permutations,
            "p_two_sided": interaction_p,
        },
        {
            "test": "platform_main_exact_unit_permutation",
            "estimate": platform_estimate,
            "estimate_definition": "TGS_minus_NGS_mean_pair_vaf",
            "n_units": len(unit_rows),
            "exact_permutations": platform_permutations,
            "p_two_sided": platform_p,
        },
    ]
    tests_path = os.path.join(args.output, "exact_unit_tests.tsv")
    with open(tests_path, "w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(tests[0]), delimiter="\t")
        writer.writeheader()
        writer.writerows(tests)

    contract = [
        ("retained_rows", retained_rows),
        ("molecular_units", len(unit_rows)),
        ("NGS_units", platform_counts["NGS"]),
        ("TGS_units", platform_counts["TGS"]),
        ("linear_lane", linear_lane),
        ("comparison_lane", graph_lane),
        ("incomplete_variant_unit_pairs_excluded", incomplete_pairs),
    ]
    contract_path = os.path.join(args.output, "unit_sensitivity_contract.tsv")
    with open(contract_path, "w", newline="") as handle:
        writer = csv.writer(handle, delimiter="\t", lineterminator="\n")
        writer.writerow(["metric", "value"])
        writer.writerows(contract)

    print(
        f"PASS units={len(unit_rows)} NGS={platform_counts['NGS']} "
        f"TGS={platform_counts['TGS']} incomplete_pairs={incomplete_pairs}"
    )


if __name__ == "__main__":
    main()
