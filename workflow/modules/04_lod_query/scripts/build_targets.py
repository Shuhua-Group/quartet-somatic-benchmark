#!/usr/bin/env python3
"""Build the frozen LOD target BED deterministically from exact review alleles."""

import argparse
import csv
from pathlib import Path


REGISTERED = [f"chr{i}" for i in range(1, 23)] + ["chrX"]


def load_fai(path: Path):
    lengths = {}
    order = []
    with path.open(encoding="utf-8") as handle:
        for line in handle:
            fields = line.rstrip("\n").split("\t")
            if len(fields) < 2:
                raise SystemExit(f"invalid FAI line: {line.rstrip()}")
            chrom, length = fields[0], int(fields[1])
            if chrom in lengths:
                raise SystemExit(f"duplicate FAI contig: {chrom}")
            lengths[chrom] = length
            order.append(chrom)
    if [chrom for chrom in order if chrom in REGISTERED] != REGISTERED:
        raise SystemExit("FAI primary-contig order is not chr1-22,X")
    return lengths, {chrom: index for index, chrom in enumerate(order)}


def read_sites(path: Path, lengths, rank):
    with path.open(encoding="utf-8-sig", newline="") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        required = {"variant_id", "chrom", "pos", "ref", "alt"}
        if reader.fieldnames is None or not required.issubset(reader.fieldnames):
            raise SystemExit(f"site table lacks required fields: {sorted(required)}")
        rows = list(reader)
    seen = set()
    for row in rows:
        chrom, pos, ref, alt = row["chrom"], int(row["pos"]), row["ref"], row["alt"]
        variant_id = f"{chrom}:{pos}:{ref}:{alt}"
        if row["variant_id"] != variant_id:
            raise SystemExit(f"variant identity mismatch: {row['variant_id']} != {variant_id}")
        if variant_id in seen:
            raise SystemExit(f"duplicate variant: {variant_id}")
        if chrom not in REGISTERED or chrom not in rank or chrom not in lengths:
            raise SystemExit(f"unregistered contig: {variant_id}")
        if len(ref) != 1 or len(alt) != 1 or ref not in "ACGT" or alt not in "ACGT" or ref == alt:
            raise SystemExit(f"LOD review universe is not a canonical biallelic SNV: {variant_id}")
        if pos < 1 or pos > lengths[chrom]:
            raise SystemExit(f"site outside reference bounds: {variant_id}")
        seen.add(variant_id)
    rows.sort(key=lambda row: (rank[row["chrom"]], int(row["pos"]), row["ref"], row["alt"]))
    return rows


def merge_intervals(intervals):
    merged = []
    for chrom, start, end in intervals:
        if merged and merged[-1][0] == chrom and start <= merged[-1][2]:
            merged[-1] = (chrom, merged[-1][1], max(end, merged[-1][2]))
        else:
            merged.append((chrom, start, end))
    return merged


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--sites", type=Path, required=True)
    parser.add_argument("--fai", type=Path, required=True)
    parser.add_argument("--padding", type=int, required=True)
    parser.add_argument("--expected-sites", type=int, required=True)
    parser.add_argument("--expected-intervals", type=int, required=True)
    parser.add_argument("--output-bed", type=Path, required=True)
    parser.add_argument("--output-sites", type=Path, required=True)
    args = parser.parse_args()
    if args.padding < 0:
        raise SystemExit("padding must be non-negative")
    lengths, rank = load_fai(args.fai)
    rows = read_sites(args.sites, lengths, rank)
    if len(rows) != args.expected_sites:
        raise SystemExit(f"site count mismatch: {len(rows)}/{args.expected_sites}")
    intervals = []
    for row in rows:
        chrom, pos = row["chrom"], int(row["pos"])
        start = max(0, pos - 1 - args.padding)
        end = min(lengths[chrom], pos + args.padding)
        intervals.append((chrom, start, end))
    intervals.sort(key=lambda item: (rank[item[0]], item[1], item[2]))
    merged = merge_intervals(intervals)
    if len(merged) != args.expected_intervals:
        raise SystemExit(f"merged interval count mismatch: {len(merged)}/{args.expected_intervals}")
    args.output_bed.parent.mkdir(parents=True, exist_ok=True)
    with args.output_bed.open("w", encoding="utf-8") as handle:
        for chrom, start, end in merged:
            handle.write(f"{chrom}\t{start}\t{end}\n")
    with args.output_sites.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(
            handle,
            fieldnames=["variant_id", "chrom", "pos", "ref", "alt"],
            delimiter="\t",
            lineterminator="\n",
        )
        writer.writeheader()
        for row in rows:
            writer.writerow({field: row[field] for field in writer.fieldnames})
    print(
        f"LOD_TARGET_BUILD=PASS sites={len(rows)} intervals={len(merged)} "
        f"padding_bp={args.padding}"
    )


if __name__ == "__main__":
    main()
