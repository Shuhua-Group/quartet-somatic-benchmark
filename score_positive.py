#!/usr/bin/env python3
"""Exact positive-site recovery for the Chinese Quartet v1.0 SNV benchmark.

Input must be a GRCh38 somatic callset, split into biallelic SNVs and normalized
against the release reference. Query-only calls are not adjudicated as FP.
"""

import argparse
import csv
import gzip
import hashlib
import json
from pathlib import Path

PUBLISHED_TRUTH_SHA256 = "c89a66a6806896ec57e3bf43fd978a32c7a8ce10de804b67d91f776d6eb34258"


def open_text(path):
    return gzip.open(path, "rt") if str(path).endswith(".gz") else open(path, "rt")


def sha256(path):
    digest = hashlib.sha256()
    with open(path, "rb") as stream:
        for block in iter(lambda: stream.read(4 * 1024 * 1024), b""):
            digest.update(block)
    return digest.hexdigest()


def parse_allele(fields, source):
    if len(fields) < 8:
        raise ValueError(f"Truncated {source} VCF record")
    chrom, pos, _, ref, alt = fields[:5]
    if chrom not in {f"chr{i}" for i in range(1, 23)} | {"chrX"}:
        if source == "truth":
            raise ValueError(f"Non-release chromosome in truth: {chrom}")
        return None
    try:
        position = int(pos)
    except ValueError as error:
        raise ValueError(f"Invalid position in {source}: {pos}") from error
    ref, alt = ref.upper(), alt.upper()
    if position < 1 or len(ref) != 1 or len(alt) != 1 or ref not in "ACGT" or alt not in "ACGT" or ref == alt:
        return None
    return (chrom, position, ref, alt)


def read_truth(path):
    truth = set()
    with open_text(path) as stream:
        for line in stream:
            if line.startswith("#") or not line.strip():
                continue
            fields = line.rstrip("\n").split("\t")
            allele = parse_allele(fields, "truth")
            if allele is None or fields[6] != "PASS":
                raise ValueError("Truth must contain only biallelic FILTER=PASS SNVs")
            if allele in truth:
                raise ValueError(f"Duplicate truth allele: {allele}")
            truth.add(allele)
    if len(truth) != 1191:
        raise ValueError(f"Expected 1,191 truth alleles, found {len(truth)}")
    return truth


def format_allele(allele):
    return f"{allele[0]}:{allele[1]}:{allele[2]}:{allele[3]}"


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--truth-vcf", type=Path, required=True)
    parser.add_argument("--query-vcf", type=Path, required=True)
    parser.add_argument("--output-dir", type=Path, required=True)
    parser.add_argument("--expected-truth-sha256", default=PUBLISHED_TRUTH_SHA256,
                        help="Expected SHA-256 of the released truth VCF")
    args = parser.parse_args(argv)
    if sha256(args.truth_vcf) != args.expected_truth_sha256:
        raise ValueError("Truth VCF SHA-256 does not match the requested release")
    truth = read_truth(args.truth_vcf)
    if args.output_dir.exists():
        raise FileExistsError(f"Refusing to overwrite output directory: {args.output_dir}")

    pass_hits, raw_hits, query_only = set(), set(), set()
    skipped_out_of_scope_records = 0
    header_seen = False
    with open_text(args.query_vcf) as stream:
        for line in stream:
            if line.startswith("#CHROM\t"):
                header_seen = True
                continue
            if line.startswith("#") or not line.strip():
                continue
            if not header_seen:
                raise ValueError("Query VCF lacks a #CHROM header")
            fields = line.rstrip("\n").split("\t")
            allele = parse_allele(fields, "query")
            if allele is None:
                skipped_out_of_scope_records += 1
                continue
            if allele in truth:
                raw_hits.add(allele)
                if fields[6] == "PASS":
                    if allele in pass_hits:
                        raise ValueError(f"Duplicate PASS truth allele: {allele}")
                    pass_hits.add(allele)
            elif fields[6] == "PASS":
                if allele in query_only:
                    raise ValueError(f"Duplicate PASS query-only allele: {allele}")
                query_only.add(allele)

    args.output_dir.mkdir(parents=True)
    with (args.output_dir / "truth_status.tsv").open("w") as stream:
        writer = csv.writer(stream, delimiter="\t", lineterminator="\n")
        writer.writerow(["variant_id", "exact_PASS", "raw_exact_present"])
        for allele in sorted(truth):
            writer.writerow([format_allele(allele), int(allele in pass_hits), int(allele in raw_hits)])
    with (args.output_dir / "query_only_unresolved.tsv").open("w") as stream:
        writer = csv.writer(stream, delimiter="\t", lineterminator="\n")
        writer.writerow(["variant_id", "status"])
        for allele in sorted(query_only):
            writer.writerow([format_allele(allele), "UNRESOLVED_NOT_FP"])

    metrics = {
        "release": "v1.0",
        "zenodo_doi": "10.5281/zenodo.23131138",
        "truth_n": len(truth),
        "TP_exact_PASS": len(pass_hits),
        "FN_not_exact_PASS": len(truth) - len(pass_hits),
        "positive_site_recovery": len(pass_hits) / len(truth),
        "exact_present_in_supplied_query_VCF": len(raw_hits),
        "query_only_PASS_unresolved": len(query_only),
        "skipped_non_release_chromosome_or_non_SNV_records": skipped_out_of_scope_records,
        "FP": None,
        "precision": None,
        "F1": None,
        "truth_sha256": sha256(args.truth_vcf),
        "query_sha256": sha256(args.query_vcf),
        "scope": "Exact positive-site recovery only; query-only calls are not false positives",
    }
    (args.output_dir / "metrics.json").write_text(json.dumps(metrics, indent=2) + "\n")
    print(json.dumps({key: metrics[key] for key in ("TP_exact_PASS", "FN_not_exact_PASS", "positive_site_recovery", "query_only_PASS_unresolved")}, indent=2))


if __name__ == "__main__":
    main()
