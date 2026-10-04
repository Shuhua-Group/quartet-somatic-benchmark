#!/usr/bin/env python3
import argparse
import csv
import gzip
import hashlib
import math
import random
from collections import defaultdict
from pathlib import Path


LANES = ("linear", "pangenome_cpc1hprc1")
STRATA = (("LCL5", "NGS"), ("LCL5", "HIFI"), ("LCL6", "NGS"), ("LCL6", "HIFI"))


def quantile(values, probability):
    x = sorted(values)
    if not x:
        return math.nan
    pos = (len(x) - 1) * probability
    lo = int(math.floor(pos))
    hi = int(math.ceil(pos))
    if lo == hi:
        return x[lo]
    return x[lo] * (hi - pos) + x[hi] * (pos - lo)


def exact_signflip(deltas):
    n = len(deltas)
    observed = abs(sum(deltas) / n)
    tolerance = max(1e-15, observed * 1e-12)
    total = 1 << n
    extreme = 0
    for bits in range(total):
        permuted = sum((1 if (bits >> i) & 1 else -1) * deltas[i] for i in range(n)) / n
        if abs(permuted) + tolerance >= observed:
            extreme += 1
    return extreme / total, extreme, total


def holm_adjust(pvalues):
    m = len(pvalues)
    order = sorted(range(m), key=lambda i: pvalues[i])
    adjusted = [math.nan] * m
    running = 0.0
    for rank, index in enumerate(order):
        value = min(1.0, (m - rank) * pvalues[index])
        running = max(running, value)
        adjusted[index] = running
    return adjusted


def bootstrap_mean_ci(deltas, replicates, seed):
    rng = random.Random(seed)
    n = len(deltas)
    values = []
    for _ in range(replicates):
        values.append(sum(deltas[rng.randrange(n)] for _ in range(n)) / n)
    return quantile(values, 0.025), quantile(values, 0.975)


def run(input_path, output_dir, bootstraps):
    output = Path(output_dir)
    output.mkdir(parents=True, exist_ok=True)
    required = {"variant_id", "target", "platform", "lane", "molecular_unit", "ref_count", "alt_count"}
    pair_rows = defaultdict(dict)
    stratum_qc = defaultdict(lambda: {"rows": 0, "alt_zero": 0, "alt_sum": 0, "depth_sum": 0})
    variants = set()
    source_rows = 0

    with gzip.open(input_path, "rt", newline="") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        if not required.issubset(reader.fieldnames or []):
            raise SystemExit(f"input column contract failed: {sorted(required - set(reader.fieldnames or []))}")
        for row in reader:
            source_rows += 1
            target = row["target"]
            platform = row["platform"]
            lane = row["lane"]
            if (target, platform) not in STRATA or lane not in LANES:
                raise SystemExit(f"unexpected factor level: {target}/{platform}/{lane}")
            alt = int(row["alt_count"])
            ref = int(row["ref_count"])
            if alt < 0 or ref < 0 or alt + ref <= 0:
                raise SystemExit("invalid count row")
            key = (row["variant_id"], target, platform, row["molecular_unit"])
            if lane in pair_rows[key]:
                raise SystemExit(f"duplicate lane row: {key}/{lane}")
            pair_rows[key][lane] = (alt, ref)
            variants.add(row["variant_id"])
            qc = stratum_qc[(target, platform, lane)]
            qc["rows"] += 1
            qc["alt_zero"] += int(alt == 0)
            qc["alt_sum"] += alt
            qc["depth_sum"] += alt + ref

    if source_rows != 69136 or len(variants) != 1192:
        raise SystemExit(f"source contract failed rows={source_rows} variants={len(variants)}")
    incomplete = [key for key, value in pair_rows.items() if set(value) != set(LANES)]
    if incomplete:
        raise SystemExit(f"incomplete lane pairs={len(incomplete)} first={incomplete[:3]}")

    aggregate = defaultdict(lambda: {lane: [0, 0, set()] for lane in LANES})
    site_pairs = defaultdict(list)
    for (variant, target, platform, unit), lanes in pair_rows.items():
        for lane, (alt, ref) in lanes.items():
            record = aggregate[(target, platform, unit)][lane]
            record[0] += alt
            record[1] += ref
            record[2].add(variant)
        linear_alt, linear_ref = lanes["linear"]
        graph_alt, graph_ref = lanes["pangenome_cpc1hprc1"]
        site_pairs[(target, platform, unit)].append((
            variant,
            linear_alt / (linear_alt + linear_ref),
            graph_alt / (graph_alt + graph_ref),
        ))

    unit_rows = []
    grouped_deltas = defaultdict(list)
    for target, platform in STRATA:
        keys = sorted(key for key in aggregate if key[:2] == (target, platform))
        for key in keys:
            unit = key[2]
            linear_alt, linear_ref, linear_variants = aggregate[key]["linear"]
            graph_alt, graph_ref, graph_variants = aggregate[key]["pangenome_cpc1hprc1"]
            if linear_variants != graph_variants or len(linear_variants) != 1192:
                raise SystemExit(f"unit variant-pair contract failed: {key}")
            linear_vaf = linear_alt / (linear_alt + linear_ref)
            graph_vaf = graph_alt / (graph_alt + graph_ref)
            pairs = site_pairs[key]
            site_deltas = [graph_site_vaf - linear_site_vaf for _, linear_site_vaf, graph_site_vaf in pairs]
            mean_linear_site_vaf = sum(value[1] for value in pairs) / len(pairs)
            mean_graph_site_vaf = sum(value[2] for value in pairs) / len(pairs)
            mean_site_delta = sum(site_deltas) / len(site_deltas)
            pooled_delta = graph_vaf - linear_vaf
            grouped_deltas[(target, platform)].append(mean_site_delta)
            unit_rows.append({
                "target": target, "platform": platform, "molecular_unit": unit,
                "paired_variants": len(linear_variants),
                "mean_linear_site_vaf": format(mean_linear_site_vaf, ".17g"),
                "mean_graph_site_vaf": format(mean_graph_site_vaf, ".17g"),
                "mean_site_delta_graph_minus_linear": format(mean_site_delta, ".17g"),
                "median_site_delta_graph_minus_linear": format(quantile(site_deltas, 0.5), ".17g"),
                "linear_alt": linear_alt, "linear_ref": linear_ref,
                "linear_depth": linear_alt + linear_ref, "linear_vaf": format(linear_vaf, ".17g"),
                "graph_alt": graph_alt, "graph_ref": graph_ref,
                "graph_depth": graph_alt + graph_ref, "graph_vaf": format(graph_vaf, ".17g"),
                "pooled_delta_graph_minus_linear": format(pooled_delta, ".17g"),
            })

    expected_units = {("LCL5", "NGS"): 8, ("LCL5", "HIFI"): 5,
                      ("LCL6", "NGS"): 11, ("LCL6", "HIFI"): 5}
    if {key: len(value) for key, value in grouped_deltas.items()} != expected_units:
        raise SystemExit(f"unit count contract failed: {dict((k, len(v)) for k, v in grouped_deltas.items())}")

    test_rows = []
    for index, key in enumerate(STRATA):
        deltas = grouped_deltas[key]
        pvalue, extreme, total = exact_signflip(deltas)
        ci_low, ci_high = bootstrap_mean_ci(deltas, bootstraps, 20260901 + index)
        test_rows.append({
            "target": key[0], "platform": key[1], "n_technical_molecular_units": len(deltas),
            "estimand": "mean_unit_of_mean_site_graph_minus_linear_vaf",
            "estimate": sum(deltas) / len(deltas), "median_unit_delta": quantile(deltas, 0.5),
            "bootstrap_ci95_low": ci_low, "bootstrap_ci95_high": ci_high,
            "unit_bootstrap_replicates": bootstraps,
            "exact_signflip_extreme": extreme, "exact_signflip_permutations": total,
            "p_two_sided_exact": pvalue,
        })
    adjusted = holm_adjust([row["p_two_sided_exact"] for row in test_rows])
    for row, value in zip(test_rows, adjusted):
        row["p_holm_four_strata"] = value

    with open(output / "unit_paired_vaf.tsv", "w", newline="") as handle:
        writer = csv.DictWriter(handle, delimiter="\t", fieldnames=list(unit_rows[0]), lineterminator="\n")
        writer.writeheader()
        writer.writerows(unit_rows)
    with open(output / "exact_unit_tests.tsv", "w", newline="") as handle:
        fields = list(test_rows[0])
        writer = csv.DictWriter(handle, delimiter="\t", fieldnames=fields, lineterminator="\n")
        writer.writeheader()
        writer.writerows(test_rows)
    with open(output / "stratum_input_qc.tsv", "w", newline="") as handle:
        fields = ["target", "platform", "lane", "rows", "alt_zero_rows", "pooled_alt", "pooled_depth", "pooled_vaf"]
        writer = csv.DictWriter(handle, delimiter="\t", fieldnames=fields, lineterminator="\n")
        writer.writeheader()
        for target, platform in STRATA:
            for lane in LANES:
                value = stratum_qc[(target, platform, lane)]
                writer.writerow({"target": target, "platform": platform, "lane": lane,
                                 "rows": value["rows"], "alt_zero_rows": value["alt_zero"],
                                 "pooled_alt": value["alt_sum"], "pooled_depth": value["depth_sum"],
                                 "pooled_vaf": format(value["alt_sum"] / value["depth_sum"], ".17g")})

    with open(output / "analysis_contract.tsv", "w") as handle:
        handle.write("metric\tvalue\n")
        for key, value in (
            ("source_rows", source_rows), ("variants", len(variants)),
            ("technical_molecular_units", len(unit_rows)), ("paired_lane_comparisons", len(unit_rows)),
            ("incomplete_pairs", 0), ("prespecified_tests", 4),
            ("multiplicity", "HOLM_FOUR_STRATA"), ("unit_bootstraps", bootstraps),
            ("inference_scope", "TECHNICAL_MOLECULAR_UNIT_ROBUSTNESS"),
        ):
            handle.write(f"{key}\t{value}\n")

    with open(output / "manuscript_results.txt", "w") as handle:
        handle.write("Paired molecular-unit analysis of the 1,192 scoring variants found small graph-minus-linear mean site-level VAF differences in all four prespecified target-by-platform strata. ")
        pieces = []
        for row in test_rows:
            pieces.append(f"{row['target']}-{row['platform']}: mean delta={row['estimate']:.6g}, n={row['n_technical_molecular_units']} technical molecular units, exact two-sided P={row['p_two_sided_exact']:.6g}, Holm-adjusted P={row['p_holm_four_strata']:.6g}")
        handle.write("; ".join(pieces) + ". These analyses quantify technical lane robustness and do not constitute biological population-level inference.\n")

    digest = hashlib.sha256(Path(input_path).read_bytes()).hexdigest()
    with open(output / "input_identity.tsv", "w") as handle:
        handle.write("input\tsha256\n")
        handle.write(f"{input_path}\t{digest}\n")
    print(f"GLMM_B_EXACT_UNIT=PASS variants=1192 units={len(unit_rows)} tests=4")


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--input", required=True)
    parser.add_argument("--output", required=True)
    parser.add_argument("--bootstraps", required=True, type=int)
    args = parser.parse_args()
    if args.bootstraps < 10000:
        raise SystemExit("unit bootstrap contract requires at least 10000 replicates")
    run(args.input, args.output, args.bootstraps)


if __name__ == "__main__":
    main()
