#!/usr/bin/env python3
"""Targeted ONT BAM audit at frozen Quartet primary-scoring SNVs.

This script does not copy reads. It uses the BAM index to count the frozen REF
and ALT alleles at each site under the mapping/base-quality thresholds relevant
to the ClairS-TO run, then writes only aggregate per-locus counts.
"""

from __future__ import annotations

import argparse
import csv
import math
import statistics
import sys
from collections import Counter
from pathlib import Path

import pysam


BQ_THRESHOLDS = (0, 10, 15, 20)
MQ_THRESHOLD = 20
EXCLUDE_FLAGS = 2316
MIN_COVERAGE = 4
MIN_ALT_READS = 3
MIN_AF = 0.05


def safe_div(num: int, den: int) -> float:
    return num / den if den else float("nan")


def fmt_float(value: float) -> str:
    return "NA" if math.isnan(value) else f"{value:.6f}"


def read_truth(vcf_path: str):
    with pysam.VariantFile(vcf_path) as vcf:
        rows = []
        for rec in vcf:
            if len(rec.ref) != 1:
                continue
            for alt in rec.alts or ():
                if len(alt) == 1 and rec.ref.upper() in "ACGT" and alt.upper() in "ACGT":
                    rows.append((rec.contig, rec.pos, rec.ref.upper(), alt.upper()))
        return rows


def query_position_at_reference(read: pysam.AlignedSegment, target0: int):
    """Return the query index aligned to target0 without expanding long-read CIGARs."""
    ref_pos = read.reference_start
    query_pos = 0
    for operation, length in read.cigartuples or ():
        if operation in (0, 7, 8):  # M, =, X
            if ref_pos <= target0 < ref_pos + length:
                return query_pos + (target0 - ref_pos)
            ref_pos += length
            query_pos += length
        elif operation in (1, 4):  # insertion or soft clip
            query_pos += length
        elif operation in (2, 3):  # deletion or reference skip
            if ref_pos <= target0 < ref_pos + length:
                return None
            ref_pos += length
        elif operation in (5, 6):  # hard clip or padding
            continue
    return None


def count_site(bam: pysam.AlignmentFile, chrom: str, pos: int, ref: str, alt: str):
    counts = {
        q: {
            "dp": 0,
            "ref": 0,
            "alt": 0,
            "other": 0,
            "alt_fwd": 0,
            "alt_rev": 0,
        }
        for q in BQ_THRESHOLDS
    }
    observed = False
    target0 = pos - 1
    for aln in bam.fetch(chrom, target0, target0 + 1):
        if aln.mapping_quality < MQ_THRESHOLD or (aln.flag & EXCLUDE_FLAGS):
            continue
        qpos = query_position_at_reference(aln, target0)
        if qpos is None or aln.query_sequence is None or qpos >= len(aln.query_sequence):
            continue
        observed = True
        base = aln.query_sequence[qpos].upper()
        qualities = aln.query_qualities
        bq = int(qualities[qpos]) if qualities is not None else 0
        for threshold in BQ_THRESHOLDS:
            if bq < threshold:
                continue
            c = counts[threshold]
            c["dp"] += 1
            if base == ref:
                c["ref"] += 1
            elif base == alt:
                c["alt"] += 1
                if aln.is_reverse:
                    c["alt_rev"] += 1
                else:
                    c["alt_fwd"] += 1
            else:
                c["other"] += 1
    return observed, counts


def candidate_gate(c: dict[str, int]) -> bool:
    af = safe_div(c["alt"], c["dp"])
    return (
        c["dp"] >= MIN_COVERAGE
        and c["alt"] >= MIN_ALT_READS
        and not math.isnan(af)
        and af >= MIN_AF
    )


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--bam", required=True)
    ap.add_argument("--truth-vcf", required=True)
    ap.add_argument("--output", required=True)
    args = ap.parse_args()

    truth = read_truth(args.truth_vcf)
    if len(truth) != 1192:
        raise SystemExit(f"Expected 1192 primary-scoring SNVs, found {len(truth)}")

    output = Path(args.output)
    output.parent.mkdir(parents=True, exist_ok=True)
    fields = ["variant_id", "chrom", "pos", "ref", "alt", "pileup_observed"]
    for q in BQ_THRESHOLDS:
        fields.extend(
            [
                f"dp_bq{q}",
                f"ref_bq{q}",
                f"alt_bq{q}",
                f"other_bq{q}",
                f"alt_fwd_bq{q}",
                f"alt_rev_bq{q}",
                f"af_bq{q}",
                f"candidate_gate_bq{q}",
            ]
        )

    aggregate = {q: Counter() for q in BQ_THRESHOLDS}
    dp_values = {q: [] for q in BQ_THRESHOLDS}
    af_values = {q: [] for q in BQ_THRESHOLDS}

    with pysam.AlignmentFile(args.bam, "rb") as bam, output.open("w", newline="") as out:
        writer = csv.DictWriter(out, fieldnames=fields, delimiter="\t", lineterminator="\n")
        writer.writeheader()
        for idx, (chrom, pos, ref, alt) in enumerate(truth, 1):
            observed, site_counts = count_site(bam, chrom, pos, ref, alt)
            row = {
                "variant_id": f"{chrom}:{pos}:{ref}:{alt}",
                "chrom": chrom,
                "pos": pos,
                "ref": ref,
                "alt": alt,
                "pileup_observed": int(observed),
            }
            for q, c in site_counts.items():
                af = safe_div(c["alt"], c["dp"])
                gate = candidate_gate(c)
                row.update(
                    {
                        f"dp_bq{q}": c["dp"],
                        f"ref_bq{q}": c["ref"],
                        f"alt_bq{q}": c["alt"],
                        f"other_bq{q}": c["other"],
                        f"alt_fwd_bq{q}": c["alt_fwd"],
                        f"alt_rev_bq{q}": c["alt_rev"],
                        f"af_bq{q}": fmt_float(af),
                        f"candidate_gate_bq{q}": int(gate),
                    }
                )
                aggregate[q]["covered"] += int(c["dp"] > 0)
                aggregate[q]["dp_ge4"] += int(c["dp"] >= MIN_COVERAGE)
                aggregate[q]["alt_ge1"] += int(c["alt"] >= 1)
                aggregate[q]["alt_ge3"] += int(c["alt"] >= MIN_ALT_READS)
                aggregate[q]["af_ge5"] += int(not math.isnan(af) and af >= MIN_AF)
                aggregate[q]["candidate_gate"] += int(gate)
                aggregate[q]["candidate_bistrand"] += int(
                    gate and c["alt_fwd"] >= 1 and c["alt_rev"] >= 1
                )
                target_band = (
                    c["dp"] >= MIN_COVERAGE
                    and c["alt"] >= MIN_ALT_READS
                    and not math.isnan(af)
                    and MIN_AF <= af <= 0.30
                )
                aggregate[q]["target_band_gate"] += int(target_band)
                aggregate[q]["target_band_bistrand"] += int(
                    target_band and c["alt_fwd"] >= 1 and c["alt_rev"] >= 1
                )
                dp_values[q].append(c["dp"])
                if c["dp"] > 0:
                    af_values[q].append(af)
            writer.writerow(row)
            out.flush()
            if idx % 10 == 0:
                print(f"processed={idx}/1192", file=sys.stderr, flush=True)

    summary = output.with_name(output.stem + ".summary.tsv")
    with summary.open("w", newline="") as out:
        fields = [
            "bq_threshold",
            "n_truth",
            "covered",
            "dp_ge4",
            "alt_ge1",
            "alt_ge3",
            "af_ge5pct",
            "candidate_gate",
            "candidate_bistrand",
            "target_band_gate",
            "target_band_bistrand",
            "median_dp",
            "median_af_all_covered",
        ]
        writer = csv.DictWriter(out, fieldnames=fields, delimiter="\t", lineterminator="\n")
        writer.writeheader()
        for q in BQ_THRESHOLDS:
            a = aggregate[q]
            writer.writerow(
                {
                    "bq_threshold": q,
                    "n_truth": len(truth),
                    "covered": a["covered"],
                    "dp_ge4": a["dp_ge4"],
                    "alt_ge1": a["alt_ge1"],
                    "alt_ge3": a["alt_ge3"],
                    "af_ge5pct": a["af_ge5"],
                    "candidate_gate": a["candidate_gate"],
                    "candidate_bistrand": a["candidate_bistrand"],
                    "target_band_gate": a["target_band_gate"],
                    "target_band_bistrand": a["target_band_bistrand"],
                    "median_dp": f"{statistics.median(dp_values[q]):.1f}",
                    "median_af_all_covered": (
                        f"{statistics.median(af_values[q]):.6f}" if af_values[q] else "NA"
                    ),
                }
            )

    print(f"wrote={output}")
    print(f"wrote={summary}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
