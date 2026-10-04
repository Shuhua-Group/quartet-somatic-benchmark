#!/usr/bin/env python3
from __future__ import annotations

import argparse
import csv
import statistics
from collections import Counter, defaultdict
from pathlib import Path

import pysam

from common import (allele_type, dump_json, load_config, open_text,
                    paths_by_contig, read_tsv, resolve_file_pattern,
                    sha256, variant_key, write_tsv)
from technical_unit_common import header_rg_contexts, parse_unit


FIELDS = [
    "variant_id", "chrom", "pos", "ref", "alt", "type", "dataset_id",
    "sample", "platform", "reference_space", "reference_arm", "lane",
    "architecture", "unit_id", "unit_type", "molecular_unit", "library_id",
    "sequencing_site", "run_date", "material_id", "material_lot",
    "biospecimen_id", "extraction_date", "cell_passage", "provenance_status",
    "ref_count", "alt_count", "other_count", "deletion_count", "usable_depth",
    "allelic_depth", "vaf", "alt_fwd", "alt_rev", "median_mq", "median_bq",
    "dataset_median_mq", "dataset_median_bq", "unparsed_reads_at_locus",
    "counter_status",
]


def blank_counts() -> dict[str, object]:
    return {"ref_count": 0, "alt_count": 0, "other_count": 0,
            "deletion_count": 0, "usable_depth": 0, "alt_fwd": 0,
            "alt_rev": 0, "mqs": [], "bqs": []}


def count_locus(bam: pysam.AlignmentFile, chrom: str, pos: int, ref: str, alt: str,
                min_bq: int, min_mq: int, parser_name: str,
                rg_context: dict[str, str], known_units: set[str]) -> tuple[
                    dict[str, dict[str, object]], list[int], list[int], Counter]:
    by_unit: dict[str, dict[str, object]] = defaultdict(blank_counts)
    dataset_mqs: list[int] = []
    dataset_bqs: list[int] = []
    parser_counts: Counter = Counter()
    seen: set[str] = set()
    columns = bam.pileup(
        chrom, pos - 1, pos, truncate=True, stepper="samtools",
        min_base_quality=0, min_mapping_quality=0, ignore_overlaps=True,
        ignore_orphans=False, max_depth=1000000,
    )
    for column in columns:
        if column.reference_pos != pos - 1:
            continue
        for pileup_read in column.pileups:
            read = pileup_read.alignment
            if read.query_name in seen:
                continue
            if (read.is_unmapped or read.is_secondary or read.is_supplementary
                    or read.is_duplicate or read.is_qcfail or pileup_read.is_refskip
                    or read.mapping_quality < min_mq):
                continue
            unit_id, parse_status = parse_unit(read, parser_name, rg_context, known_units)
            if parse_status != "OK" or unit_id is None:
                parser_counts[parse_status] += 1
                seen.add(read.query_name)
                continue
            counts = by_unit[unit_id]
            if pileup_read.is_del or pileup_read.query_position is None:
                counts["deletion_count"] = int(counts["deletion_count"]) + 1
                counts["usable_depth"] = int(counts["usable_depth"]) + 1
                counts["mqs"].append(read.mapping_quality)
                dataset_mqs.append(read.mapping_quality)
                seen.add(read.query_name)
                continue
            qpos = pileup_read.query_position
            qualities = read.query_qualities
            base_quality = qualities[qpos] if qualities is not None else 60
            if base_quality < min_bq:
                continue
            seen.add(read.query_name)
            counts["usable_depth"] = int(counts["usable_depth"]) + 1
            counts["mqs"].append(read.mapping_quality)
            counts["bqs"].append(base_quality)
            dataset_mqs.append(read.mapping_quality)
            dataset_bqs.append(base_quality)
            base = read.query_sequence[qpos].upper()
            if base == alt.upper():
                counts["alt_count"] = int(counts["alt_count"]) + 1
                key = "alt_rev" if read.is_reverse else "alt_fwd"
                counts[key] = int(counts[key]) + 1
            elif base == ref.upper():
                counts["ref_count"] = int(counts["ref_count"]) + 1
            else:
                counts["other_count"] = int(counts["other_count"]) + 1
    return by_unit, dataset_mqs, dataset_bqs, parser_counts


def median(values: list[int]) -> float:
    return round(float(statistics.median(values)), 2) if values else 0.0


def load_candidates(path: str) -> list[tuple[str, int, str, str]]:
    candidates = []
    seen = set()
    with pysam.VariantFile(path) as vcf:
        for record in vcf:
            for alt in record.alts or []:
                key = (record.chrom, record.pos, record.ref, alt)
                if key in seen:
                    raise RuntimeError(f"duplicate candidate allele: {key}")
                if allele_type(record.ref, alt) != "SNV":
                    raise RuntimeError(f"v1.7 recount is SNV-only: {key}")
                seen.add(key)
                candidates.append(key)
    return candidates


def main() -> None:
    parser = argparse.ArgumentParser(
        description="Recount all candidate SNVs by auditable flowcell/lane or HiFi movie"
    )
    parser.add_argument("--config", required=True)
    parser.add_argument("--dataset-manifest", required=True)
    parser.add_argument("--unit-manifest", required=True)
    parser.add_argument("--candidates", required=True)
    parser.add_argument("--dataset-id", required=True)
    parser.add_argument("--output", required=True)
    parser.add_argument("--qc-output", required=True)
    parser.add_argument("--complete-marker", required=True)
    parser.add_argument("--allow-unparsed", action="store_true")
    args = parser.parse_args()

    config = load_config(args.config)
    dataset_matches = [row for row in read_tsv(args.dataset_manifest)
                       if row["dataset_id"] == args.dataset_id]
    if len(dataset_matches) != 1:
        raise RuntimeError(f"dataset_id must resolve exactly once: {args.dataset_id}")
    dataset = dataset_matches[0]
    if dataset["reference_space"] != "GRCh38":
        raise RuntimeError("v1.7 formal recount is restricted to GRCh38")
    units = [row for row in read_tsv(args.unit_manifest)
             if row["sample"] == dataset["sample"]
             and row["platform"] == dataset["platform"]]
    expected_key = "expected_ngs_units" if dataset["platform"] == "NGS" else "expected_hifi_units"
    expected_n = int(config["technical_unit_recount"][expected_key][dataset["sample"]])
    if len(units) != expected_n:
        raise RuntimeError(f"{args.dataset_id}: expected {expected_n} units, found {len(units)}")
    unit_meta = {row["unit_id"]: row for row in units}
    known_units = set(unit_meta)
    candidates = load_candidates(args.candidates)
    expected_candidates = int(config["technical_unit_recount"]["expected_candidate_loci"])
    if len(candidates) != expected_candidates:
        raise RuntimeError(
            f"candidate freeze mismatch: expected {expected_candidates}, observed {len(candidates)}"
        )
    paths = resolve_file_pattern(dataset["bam_glob"])
    if not paths:
        raise FileNotFoundError(f"BAM glob unresolved: {dataset['bam_glob']}")
    shard_map = paths_by_contig(paths) if len(paths) > 1 else {}
    by_chrom: dict[str, list[tuple[str, int, str, str]]] = defaultdict(list)
    for candidate in candidates:
        by_chrom[candidate[0]].append(candidate)

    Path(args.output).parent.mkdir(parents=True, exist_ok=True)
    thresholds = config["thresholds"]
    min_bq = int(thresholds["min_base_quality"])
    min_mq = int(thresholds["min_mapping_quality"])
    fasta = config["references"]["GRCh38"]["fasta"]
    parser_totals: Counter = Counter()
    loci_written = 0
    row_count = 0
    with open_text(args.output, "wt") as handle:
        writer = csv.DictWriter(handle, delimiter="\t", fieldnames=FIELDS,
                                lineterminator="\n")
        writer.writeheader()
        for chrom, chrom_candidates in by_chrom.items():
            bam_path = paths[0] if len(paths) == 1 else shard_map.get(chrom)
            if bam_path is None:
                raise FileNotFoundError(f"{args.dataset_id}: missing BAM shard for {chrom}")
            mode = "rc" if bam_path.endswith(".cram") else "rb"
            with pysam.AlignmentFile(bam_path, mode, reference_filename=fasta) as bam:
                rg_context = header_rg_contexts(bam.header.to_dict())
                for locus_chrom, pos, ref, alt in chrom_candidates:
                    try:
                        counts_by_unit, dataset_mqs, dataset_bqs, parse_counts = count_locus(
                            bam, locus_chrom, pos, ref, alt, min_bq, min_mq,
                            dataset["unit_parser"], rg_context, known_units,
                        )
                        counter_status = "OK"
                    except (ValueError, OSError) as exc:
                        counts_by_unit, dataset_mqs, dataset_bqs = {}, [], []
                        parse_counts = Counter()
                        counter_status = f"PILEUP_ERROR:{type(exc).__name__}"
                    parser_totals.update(parse_counts)
                    unparsed = sum(parse_counts.values())
                    dataset_mq = median(dataset_mqs)
                    dataset_bq = median(dataset_bqs)
                    for unit_id in sorted(known_units):
                        counts = counts_by_unit.get(unit_id, blank_counts())
                        ref_count = int(counts["ref_count"])
                        alt_count = int(counts["alt_count"])
                        allelic_depth = ref_count + alt_count
                        meta = unit_meta[unit_id]
                        writer.writerow({
                            "variant_id": variant_key(locus_chrom, pos, ref, alt),
                            "chrom": locus_chrom, "pos": pos, "ref": ref, "alt": alt,
                            "type": "SNV", "dataset_id": dataset["dataset_id"],
                            "sample": dataset["sample"], "platform": dataset["platform"],
                            "reference_space": dataset["reference_space"],
                            "reference_arm": dataset["reference_arm"], "lane": dataset["lane"],
                            "architecture": dataset["architecture"], "unit_id": unit_id,
                            "unit_type": meta["unit_type"],
                            "molecular_unit": f"{dataset['sample']}|{dataset['platform']}|{unit_id}",
                            "library_id": meta["library_id"],
                            "sequencing_site": meta["sequencing_site"],
                            "run_date": meta["run_date"], "material_id": meta["material_id"],
                            "material_lot": meta["material_lot"],
                            "biospecimen_id": meta["biospecimen_id"],
                            "extraction_date": meta["extraction_date"],
                            "cell_passage": meta["cell_passage"],
                            "provenance_status": meta["provenance_status"],
                            "ref_count": ref_count, "alt_count": alt_count,
                            "other_count": counts["other_count"],
                            "deletion_count": counts["deletion_count"],
                            "usable_depth": counts["usable_depth"],
                            "allelic_depth": allelic_depth,
                            "vaf": round(alt_count / allelic_depth, 8) if allelic_depth else 0,
                            "alt_fwd": counts["alt_fwd"], "alt_rev": counts["alt_rev"],
                            "median_mq": median(counts["mqs"]),
                            "median_bq": median(counts["bqs"]),
                            "dataset_median_mq": dataset_mq,
                            "dataset_median_bq": dataset_bq,
                            "unparsed_reads_at_locus": unparsed,
                            "counter_status": counter_status,
                        })
                        row_count += 1
                    loci_written += 1

    qc_row = {
        "dataset_id": dataset["dataset_id"], "candidate_loci": len(candidates),
        "loci_written": loci_written, "expected_units": len(units),
        "rows_written": row_count, "resolved_bams": len(paths),
        "unparsed_reads": sum(parser_totals.values()),
        "parser_failures": ";".join(f"{key}={value}" for key, value in sorted(parser_totals.items())),
        "gate": "PASS" if not parser_totals else "FAIL",
    }
    write_tsv(args.qc_output, [qc_row], list(qc_row))
    if parser_totals and not args.allow_unparsed:
        raise RuntimeError(f"unparsed technical-unit reads detected; inspect {args.qc_output}")
    dump_json(args.complete_marker, {
        **qc_row, "candidate_sha256": sha256(args.candidates),
        "dataset_manifest_sha256": sha256(args.dataset_manifest),
        "unit_manifest_sha256": sha256(args.unit_manifest),
    })
    print(f"{args.dataset_id}: {loci_written} loci x {len(units)} units; parser gate PASS")


if __name__ == "__main__":
    main()
