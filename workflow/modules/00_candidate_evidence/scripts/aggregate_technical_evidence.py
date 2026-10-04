#!/usr/bin/env python3
from __future__ import annotations

import argparse
import csv
from itertools import groupby
from pathlib import Path

from common import open_text, read_tsv


FIELDS = [
    "variant_id", "chrom", "pos", "ref", "alt", "type", "dataset_id", "sample",
    "platform", "reference_space", "reference_arm", "ci_primary", "ref_count",
    "alt_count", "other_count", "usable_depth", "allelic_depth", "vaf", "alt_fwd",
    "alt_rev", "median_mq", "median_bq", "counter_status",
    "included_unit_count", "excluded_unit_count", "identity_correction_status",
]


def exclusion_sets(unit_policy_path: str | None,
                   identity_policy_path: str | None) -> tuple[set[tuple[str, str, str]],
                                                               set[tuple[str, str, str]]]:
    excluded_units: set[tuple[str, str, str]] = set()
    excluded_libraries: set[tuple[str, str, str]] = set()
    if unit_policy_path:
        for row in read_tsv(unit_policy_path):
            if row["release_use"] == "EXCLUDE":
                excluded_units.add((row["sample"], row["platform"], row["unit_id"]))
    if identity_policy_path:
        for row in read_tsv(identity_policy_path):
            if row["release_use"] == "EXCLUDE":
                excluded_libraries.add((row["sample"], row["platform"], row["member_id"]))
    return excluded_units, excluded_libraries


def aggregate_group(rows: list[dict[str, str]], expected_units: int) -> dict[str, object]:
    if len(rows) != expected_units or len({row["unit_id"] for row in rows}) != expected_units:
        raise RuntimeError(
            f"technical-unit completeness failure at {rows[0]['dataset_id']}:{rows[0]['variant_id']}"
        )
    first = rows[0]
    sums = {field: sum(int(row[field]) for row in rows) for field in (
        "ref_count", "alt_count", "other_count", "usable_depth", "alt_fwd", "alt_rev"
    )}
    depth = sums["ref_count"] + sums["alt_count"]
    statuses = {row["counter_status"] for row in rows}
    # The dataset-level parser count is repeated on every emitted unit row.
    # Taking a maximum preserves its meaning; summing would multiply the same
    # failure by the number of technical units.
    unparsed = max(int(row["unparsed_reads_at_locus"]) for row in rows)
    status = "OK" if statuses == {"OK"} and unparsed == 0 else "TECHNICAL_UNIT_QC_FAIL"
    return {
        **{field: first[field] for field in (
            "variant_id", "chrom", "pos", "ref", "alt", "type", "dataset_id", "sample",
            "platform", "reference_space", "reference_arm",
        )},
        "ci_primary": "1", **sums, "allelic_depth": depth,
        "vaf": round(sums["alt_count"] / depth, 8) if depth else 0,
        "median_mq": first["dataset_median_mq"],
        "median_bq": first["dataset_median_bq"], "counter_status": status,
    }


def main() -> None:
    parser = argparse.ArgumentParser(
        description="Aggregate v1.7 technical units after fail-closed identity correction"
    )
    parser.add_argument("--dataset-manifest", required=True)
    parser.add_argument("--unit-manifest", required=True)
    parser.add_argument("--input-dir", required=True)
    parser.add_argument("--output", required=True)
    parser.add_argument("--unit-policy", default="")
    parser.add_argument("--identity-policy", default="")
    args = parser.parse_args()
    datasets = [row for row in read_tsv(args.dataset_manifest) if row["formal"] == "1"]
    units = read_tsv(args.unit_manifest)
    excluded_units, excluded_libraries = exclusion_sets(
        args.unit_policy or None, args.identity_policy or None
    )
    Path(args.output).parent.mkdir(parents=True, exist_ok=True)
    n_rows = 0
    with open_text(args.output, "wt") as out:
        writer = csv.DictWriter(out, delimiter="\t", fieldnames=FIELDS, lineterminator="\n")
        writer.writeheader()
        for dataset in datasets:
            unit_rows = [row for row in units if row["sample"] == dataset["sample"] and
                         row["platform"] == dataset["platform"]]
            all_unit_ids = {row["unit_id"] for row in unit_rows}
            excluded_ids = {
                row["unit_id"] for row in unit_rows
                if (dataset["sample"], dataset["platform"], row["unit_id"]) in excluded_units
                or (dataset["sample"], dataset["platform"], row.get("library_id", ""))
                in excluded_libraries
            }
            included_ids = all_unit_ids - excluded_ids
            if not included_ids:
                raise RuntimeError(f"identity correction removed every unit: {dataset['dataset_id']}")
            path = Path(args.input_dir) / f"{dataset['dataset_id']}.technical_units.tsv.gz"
            marker = Path(args.input_dir) / f"{dataset['dataset_id']}.complete.json"
            if not path.is_file() or not marker.is_file():
                raise FileNotFoundError(f"incomplete technical recount: {dataset['dataset_id']}")
            with open_text(path, "rt") as handle:
                reader = csv.DictReader(handle, delimiter="\t")
                seen: set[str] = set()
                for variant_id, group in groupby(reader, key=lambda row: row["variant_id"]):
                    if variant_id in seen:
                        raise RuntimeError(f"non-contiguous duplicate variant: {path}:{variant_id}")
                    seen.add(variant_id)
                    source_rows = list(group)
                    observed_ids = {row["unit_id"] for row in source_rows}
                    if len(source_rows) != len(all_unit_ids) or observed_ids != all_unit_ids:
                        raise RuntimeError(
                            f"source technical-unit completeness failure at "
                            f"{dataset['dataset_id']}:{variant_id}"
                        )
                    included_rows = [row for row in source_rows if row["unit_id"] in included_ids]
                    row = aggregate_group(included_rows, len(included_ids))
                    if row["counter_status"] != "OK":
                        raise RuntimeError(f"technical-unit QC failure: {dataset['dataset_id']}:{variant_id}")
                    row["included_unit_count"] = len(included_ids)
                    row["excluded_unit_count"] = len(excluded_ids)
                    row["identity_correction_status"] = (
                        "IDENTITY_CORRECTED" if excluded_ids else "NO_IDENTITY_EXCLUSION"
                    )
                    writer.writerow(row)
                    n_rows += 1
    print(f"formal aggregate evidence rows: {n_rows}")


if __name__ == "__main__":
    main()
