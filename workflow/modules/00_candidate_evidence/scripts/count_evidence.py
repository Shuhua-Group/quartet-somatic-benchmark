#!/usr/bin/env python3
from __future__ import annotations

import argparse
import statistics
from collections import defaultdict

import pysam

from common import (allele_type, load_config, paths_by_contig, read_tsv,
                    resolve_file_pattern, variant_key, write_tsv)


def count_allele(bam: pysam.AlignmentFile, chrom: str, pos: int, ref: str, alt: str,
                 min_bq: int, min_mq: int) -> dict[str, int | float | str]:
    kind = allele_type(ref, alt)
    counts = {"ref_count": 0, "alt_count": 0, "other_count": 0,
              "alt_fwd": 0, "alt_rev": 0, "usable_depth": 0}
    mqs: list[int] = []
    bqs: list[int] = []
    seen: set[str] = set()
    if kind not in {"SNV", "INS", "DEL"}:
        return {**counts, "counter_status": "UNSUPPORTED_COMPLEX", "median_mq": 0, "median_bq": 0}
    try:
        columns = bam.pileup(chrom, pos - 1, pos, truncate=True, stepper="samtools",
                             min_base_quality=0, min_mapping_quality=0,
                             ignore_overlaps=True, ignore_orphans=False, max_depth=1000000)
        for col in columns:
            if col.reference_pos != pos - 1:
                continue
            for pileupread in col.pileups:
                aln = pileupread.alignment
                if aln.query_name in seen:
                    continue
                if aln.is_unmapped or aln.is_secondary or aln.is_supplementary or aln.is_duplicate or aln.is_qcfail:
                    continue
                if aln.mapping_quality < min_mq or pileupread.is_refskip or pileupread.query_position is None:
                    continue
                qpos = pileupread.query_position
                qualities = aln.query_qualities
                bq = qualities[qpos] if qualities is not None else 60
                if bq < min_bq:
                    continue
                seen.add(aln.query_name)
                counts["usable_depth"] += 1
                mqs.append(aln.mapping_quality)
                bqs.append(bq)
                observed = "OTHER"
                if kind == "SNV":
                    base = aln.query_sequence[qpos].upper()
                    if base == alt.upper():
                        observed = "ALT"
                    elif base == ref.upper():
                        observed = "REF"
                elif kind == "INS":
                    insertion = alt[len(ref):].upper()
                    if pileupread.indel == len(insertion):
                        seq = aln.query_sequence[qpos + 1:qpos + 1 + len(insertion)].upper()
                        observed = "ALT" if seq == insertion else "OTHER"
                    elif pileupread.indel == 0:
                        observed = "REF"
                elif kind == "DEL":
                    deletion_length = len(ref) - len(alt)
                    if pileupread.indel == -deletion_length:
                        observed = "ALT"
                    elif pileupread.indel == 0:
                        observed = "REF"
                if observed == "ALT":
                    counts["alt_count"] += 1
                    counts["alt_rev" if aln.is_reverse else "alt_fwd"] += 1
                elif observed == "REF":
                    counts["ref_count"] += 1
                else:
                    counts["other_count"] += 1
    except (ValueError, OSError) as exc:
        return {**counts, "counter_status": f"PILEUP_ERROR:{exc}", "median_mq": 0, "median_bq": 0}
    return {
        **counts,
        "counter_status": "OK",
        "median_mq": round(statistics.median(mqs), 2) if mqs else 0,
        "median_bq": round(statistics.median(bqs), 2) if bqs else 0,
    }


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--config", required=True)
    parser.add_argument("--bam-manifest", required=True)
    parser.add_argument("--candidates", required=True)
    parser.add_argument("--coordinate", default="GRCh38")
    parser.add_argument("--output", required=True)
    args = parser.parse_args()

    config = load_config(args.config)
    fasta = config["references"][args.coordinate]["fasta"]
    thresholds = config["thresholds"]
    min_bq = int(thresholds["min_base_quality"])
    min_mq = int(thresholds["min_mapping_quality"])
    candidates = []
    with pysam.VariantFile(args.candidates) as vcf:
        for rec in vcf:
            for alt in rec.alts or []:
                candidates.append((rec.chrom, rec.pos, rec.ref, alt))

    output_rows = []
    for row in read_tsv(args.bam_manifest):
        if row["reference_space"] != args.coordinate:
            continue
        pattern = row.get("bam_glob", row.get("bam_path", ""))
        bam_paths = resolve_file_pattern(pattern)
        if not bam_paths:
            if row["required"] == "1":
                raise FileNotFoundError(f"required BAM/CRAM glob unresolved: {row['dataset_id']} -> {pattern}")
            continue

        candidates_by_chrom = defaultdict(list)
        for candidate in candidates:
            candidates_by_chrom[candidate[0]].append(candidate)
        shard_map = paths_by_contig(bam_paths) if len(bam_paths) > 1 else {}
        counted = 0
        for candidate_chrom, chrom_candidates in candidates_by_chrom.items():
            if len(bam_paths) == 1:
                bam_path = bam_paths[0]
            else:
                bam_path = shard_map.get(candidate_chrom)
                if bam_path is None:
                    if row["required"] == "1":
                        raise FileNotFoundError(
                            f"no {candidate_chrom} BAM shard for required dataset "
                            f"{row['dataset_id']} -> {pattern}"
                        )
                    continue
            mode = "rc" if bam_path.endswith(".cram") else "rb"
            with pysam.AlignmentFile(bam_path, mode, reference_filename=fasta) as bam:
                for chrom, pos, ref, alt in chrom_candidates:
                    evidence = count_allele(bam, chrom, pos, ref, alt, min_bq, min_mq)
                    depth = int(evidence["ref_count"]) + int(evidence["alt_count"])
                    output_rows.append({
                        "variant_id": variant_key(chrom, pos, ref, alt), "chrom": chrom,
                        "pos": pos, "ref": ref, "alt": alt, "type": allele_type(ref, alt),
                        "dataset_id": row["dataset_id"], "sample": row["sample"],
                        "platform": row["platform"], "reference_space": row["reference_space"],
                        "reference_arm": row["reference_arm"], "ci_primary": row["ci_primary"],
                        **evidence, "allelic_depth": depth,
                        "vaf": round(int(evidence["alt_count"]) / depth, 8) if depth else 0,
                    })
                    counted += 1
        print(f"counted {counted} loci in {row['dataset_id']} from {len(bam_paths)} alignment file(s)")

    fields = ["variant_id", "chrom", "pos", "ref", "alt", "type", "dataset_id", "sample",
              "platform", "reference_space", "reference_arm", "ci_primary", "ref_count",
              "alt_count", "other_count", "usable_depth", "allelic_depth", "vaf", "alt_fwd",
              "alt_rev", "median_mq", "median_bq", "counter_status"]
    write_tsv(args.output, output_rows, fields)


if __name__ == "__main__":
    main()
