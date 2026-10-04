#!/usr/bin/env python3
"""Reciprocal audit of GRCh38 truth loci through the RUN04 CHM13 chain.

The chain used by Picard has CHM13 as target (t) and GRCh38 as query (q).
This script maps frozen GRCh38 truth coordinates back to CHM13 blocks, inspects
the pre-liftover Strelka2 VCF, and separates coordinate loss from source-call
absence and REF/ALT-direction changes.
"""

import argparse
import bisect
import csv
import gzip
from collections import Counter, defaultdict


COMP = str.maketrans("ACGT", "TGCA")


def comp(base):
    return base.upper().translate(COMP)


def read_truth(path):
    rows = []
    with open(path, newline="") as handle:
        for row in csv.DictReader(handle, delimiter="\t"):
            if row["release_layer"].startswith("PRIMARY_") and row["scoring_eligible"] == "1":
                row["pos0"] = int(row["pos"]) - 1
                rows.append(row)
    if len(rows) != 1192:
        raise SystemExit(f"expected 1,192 primary scoring loci, observed {len(rows)}")
    return rows


def read_matrix(path):
    result = {}
    with open(path, newline="") as handle:
        for row in csv.DictReader(handle, delimiter="\t"):
            if row["release_layer"].startswith("PRIMARY_") and row["scoring_eligible"] == "1":
                result[row["variant_id"]] = row
    return result


def map_truth_with_chain(chain_path, truth_rows):
    by_chrom = defaultdict(list)
    row_by_id = {}
    for row in truth_rows:
        by_chrom[row["chrom"]].append((row["pos0"], row["variant_id"]))
        row_by_id[row["variant_id"]] = row
    positions = {chrom: [item[0] for item in sorted(items)] for chrom, items in by_chrom.items()}
    ids = {chrom: [item[1] for item in sorted(items)] for chrom, items in by_chrom.items()}
    mappings = defaultdict(list)

    with open(chain_path) as handle:
        header = None
        t_pos = q_pos = None
        for raw in handle:
            line = raw.strip()
            if not line:
                header = None
                continue
            if line.startswith("chain "):
                fields = line.split()
                header = {
                    "score": int(fields[1]), "t_name": fields[2], "t_size": int(fields[3]),
                    "t_start": int(fields[5]), "q_name": fields[7], "q_size": int(fields[8]),
                    "q_strand": fields[9], "q_start": int(fields[10]), "chain_id": fields[12],
                }
                t_pos, q_pos = header["t_start"], header["q_start"]
                continue
            if header is None:
                continue
            parts = [int(value) for value in line.split()]
            size = parts[0]
            q_name = header["q_name"]
            q_values = positions.get(q_name, [])
            if header["q_strand"] == "+":
                q_start_plus, q_end_plus = q_pos, q_pos + size
            else:
                q_start_plus = header["q_size"] - (q_pos + size)
                q_end_plus = header["q_size"] - q_pos
            left = bisect.bisect_left(q_values, q_start_plus)
            right = bisect.bisect_left(q_values, q_end_plus)
            for index in range(left, right):
                q_coord = q_values[index]
                if header["q_strand"] == "+":
                    offset = q_coord - q_pos
                else:
                    q_reverse = header["q_size"] - 1 - q_coord
                    offset = q_reverse - q_pos
                mappings[ids[q_name][index]].append({
                    "source_chrom": header["t_name"],
                    "source_pos": t_pos + offset + 1,
                    "orientation": header["q_strand"],
                    "chain_score": header["score"],
                    "chain_id": header["chain_id"],
                })
            if len(parts) == 3:
                t_pos += size + parts[1]
                q_pos += size + parts[2]
            else:
                header = None
    return mappings, row_by_id


def open_text(path):
    return gzip.open(path, "rt", encoding="utf-8", errors="replace") if path.endswith(".gz") else open(path)


def inspect_source_vcf(vcf_path, mappings, truth_by_id):
    at_position = defaultdict(list)
    for variant_id, values in mappings.items():
        for mapping in values:
            at_position[(mapping["source_chrom"], mapping["source_pos"])].append((variant_id, mapping))
    evidence = defaultdict(list)
    with open_text(vcf_path) as handle:
        for line in handle:
            if line.startswith("#"):
                continue
            fields = line.rstrip("\n").split("\t")
            key = (fields[0], int(fields[1]))
            if key not in at_position:
                continue
            for variant_id, mapping in at_position[key]:
                truth = truth_by_id[variant_id]
                for alt in fields[4].split(","):
                    if len(fields[3]) != 1 or len(alt) != 1:
                        continue
                    source_ref, source_alt = fields[3].upper(), alt.upper()
                    if mapping["orientation"] == "-":
                        projected_ref, projected_alt = comp(source_ref), comp(source_alt)
                    else:
                        projected_ref, projected_alt = source_ref, source_alt
                    if projected_ref == truth["ref"] and projected_alt == truth["alt"]:
                        relation = "EXACT_DIRECTION"
                    elif projected_ref == truth["alt"] and projected_alt == truth["ref"]:
                        relation = "REVERSED_DIRECTION"
                    else:
                        relation = "OTHER_ALLELE"
                    evidence[variant_id].append({
                        **mapping, "source_ref": source_ref, "source_alt": source_alt,
                        "source_filter": fields[6], "projected_ref": projected_ref,
                        "projected_alt": projected_alt, "relation": relation,
                    })
    return evidence


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--truth", required=True)
    parser.add_argument("--chain", required=True)
    parser.add_argument("--source-vcf", required=True)
    parser.add_argument("--lifted-matrix", required=True)
    parser.add_argument("--output", required=True)
    args = parser.parse_args()

    truth_rows = read_truth(args.truth)
    mappings, truth_by_id = map_truth_with_chain(args.chain, truth_rows)
    source = inspect_source_vcf(args.source_vcf, mappings, truth_by_id)
    lifted = read_matrix(args.lifted_matrix)
    output_rows = []
    counts = Counter()
    for truth in truth_rows:
        variant_id = truth["variant_id"]
        map_rows = mappings.get(variant_id, [])
        source_rows = source.get(variant_id, [])
        exact = [row for row in source_rows if row["relation"] == "EXACT_DIRECTION"]
        reversed_rows = [row for row in source_rows if row["relation"] == "REVERSED_DIRECTION"]
        if not map_rows:
            classification = "NO_CHAIN_MAPPING"
        elif not source_rows:
            classification = "CHAIN_MAPPED_NO_SOURCE_RECORD"
        elif exact:
            classification = "SOURCE_EXACT_DIRECTION"
        elif reversed_rows:
            classification = "SOURCE_REVERSED_DIRECTION"
        else:
            classification = "SOURCE_OTHER_ALLELE"
        counts[classification] += 1
        lifted_row = lifted[variant_id]
        output_rows.append({
            "variant_id": variant_id, "chrom": truth["chrom"], "pos": truth["pos"],
            "ref": truth["ref"], "alt": truth["alt"],
            "chain_mapping_n": len(map_rows), "source_record_n": len(source_rows),
            "source_mappings": ",".join(
                f"{row['source_chrom']}:{row['source_pos']}:{row['orientation']}"
                for row in map_rows
            ),
            "source_observations": ",".join(
                f"{row['source_ref']}>{row['source_alt']}:{row['source_filter']}:"
                f"{row['projected_ref']}>{row['projected_alt']}:{row['relation']}"
                for row in source_rows
            ),
            "source_exact_direction_n": len(exact),
            "source_reversed_direction_n": len(reversed_rows),
            "source_exact_filters": ",".join(sorted({row["source_filter"] for row in exact})),
            "classification": classification,
            "lifted_raw_exact_present": lifted_row["raw_present"],
            "lifted_PASS_record_present": lifted_row["pass_record_present"],
            "lifted_audited_PASS": lifted_row["pass_present"],
            "lifted_filter": lifted_row["filter_values"],
            "lifted_swapped": lifted_row["swapped_alleles"],
            "lifted_reverse_complemented": lifted_row["reverse_complemented_alleles"],
        })
    fields = list(output_rows[0])
    with open(args.output, "w", newline="") as handle:
        writer = csv.DictWriter(handle, fields, delimiter="\t", lineterminator="\n")
        writer.writeheader()
        writer.writerows(output_rows)
    print("\n".join(f"{key}\t{counts[key]}" for key in sorted(counts)))


if __name__ == "__main__":
    main()
