#!/usr/bin/env python3
"""Audit new independent D5 callsets against the frozen Quartet LCL5 resource.

The formal endpoint is exact-allele FILTER=PASS recovery of the 1,192 primary
scoring SNVs.  Raw exact-allele presence is diagnostic only.  Query-only calls
inside the frozen BED are enumerated but are never labelled false positives.
"""

import argparse
import csv
import gzip
import hashlib
import math
import subprocess
from collections import Counter, defaultdict
from pathlib import Path


EXPECTED_BED_INTERVALS = 11_006_084
EXPECTED_BED_BP = 2_140_707_721


def read_tsv(path):
    with open(path, newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def write_tsv(path, rows, fields):
    with open(path, "w", newline="") as handle:
        writer = csv.DictWriter(
            handle, fieldnames=fields, delimiter="\t", lineterminator="\n",
            extrasaction="ignore",
        )
        writer.writeheader()
        writer.writerows(rows)


def open_text(path):
    if str(path).endswith(".gz"):
        return gzip.open(path, "rt", encoding="utf-8", errors="replace")
    return open(path, encoding="utf-8", errors="replace")


def canon_contig(contig):
    value = contig.strip()
    if value.startswith("chr"):
        return value
    if value in {str(i) for i in range(1, 23)} | {"X", "Y"}:
        return "chr" + value
    if value in {"M", "MT"}:
        return "chrM"
    return value


def variant_key(chrom, pos, ref, alt):
    return f"{canon_contig(chrom)}:{int(pos)}:{ref.upper()}:{alt.upper()}"


def sha256(path):
    digest = hashlib.sha256()
    with open(path, "rb") as handle:
        for block in iter(lambda: handle.read(4 * 1024 * 1024), b""):
            digest.update(block)
    return digest.hexdigest()


def wilson(successes, total, z=1.959963984540054):
    if total == 0:
        return "NA", "NA", "NA"
    p = successes / total
    denominator = 1 + z * z / total
    center = (p + z * z / (2 * total)) / denominator
    half = z * math.sqrt((p * (1 - p) + z * z / (4 * total)) / total) / denominator
    return (
        f"{p:.6f}", f"{max(0, center - half):.6f}",
        f"{min(1, center + half):.6f}",
    )


def quantile(values, probability):
    values = sorted(values)
    if not values:
        return None
    position = (len(values) - 1) * probability
    lower = int(math.floor(position))
    upper = int(math.ceil(position))
    if lower == upper:
        return values[lower]
    fraction = position - lower
    return values[lower] * (1 - fraction) + values[upper] * fraction


def summarize_vaf(values):
    values = [value for value in values if value is not None]
    if not values:
        return {"vaf_n": 0, "vaf_median": "NA", "vaf_q1": "NA", "vaf_q3": "NA"}
    return {
        "vaf_n": len(values),
        "vaf_median": f"{quantile(values, 0.5):.6f}",
        "vaf_q1": f"{quantile(values, 0.25):.6f}",
        "vaf_q3": f"{quantile(values, 0.75):.6f}",
    }


def parse_info(info_text):
    values = {}
    flags = set()
    for item in (info_text or "").split(";"):
        if not item or item == ".":
            continue
        if "=" in item:
            key, value = item.split("=", 1)
            values[key] = value
        else:
            flags.add(item)
    return values, flags


def complement(base):
    return {"A": "T", "C": "G", "G": "C", "T": "A"}.get(base, base)


def source_alleles_after_liftover(ref, alt, info_values, info_flags):
    """Recover the source-build alleles used by Strelka base-count FORMAT fields.

    Picard LiftoverVcf updates REF/ALT and selected standard genotype fields, but
    Strelka's AU/CU/GU/TU fields retain the source-build nucleotide labels.  The
    original alleles or the liftover flags are therefore required for VAF.
    """
    original = info_values.get("OriginalAlleles", "").split(",")
    if len(original) >= 2:
        return original[0].upper(), original[1].upper()
    reverse = "ReverseComplementedAlleles" in info_flags
    swapped = "SwappedAlleles" in info_flags
    if swapped:
        source_ref, source_alt = alt.upper(), ref.upper()
    else:
        source_ref, source_alt = ref.upper(), alt.upper()
    if reverse:
        source_ref, source_alt = complement(source_ref), complement(source_alt)
    return source_ref, source_alt


def allele_vaf(format_text, sample_text, alt_index, ref=None, alt=None,
               info_values=None, info_flags=None):
    if not format_text or sample_text is None:
        return None
    data = dict(zip(format_text.split(":"), sample_text.split(":")))
    for field in ("AF", "VAF"):
        value = data.get(field, ".")
        if value not in {"", "."}:
            parts = value.split(",")
            try:
                return float(parts[min(alt_index, len(parts) - 1)])
            except (ValueError, IndexError):
                pass
    value = data.get("AD", ".")
    if value not in {"", "."}:
        try:
            counts = [float(part) for part in value.split(",")]
            denominator = sum(counts)
            if denominator > 0 and len(counts) > alt_index + 1:
                return counts[alt_index + 1] / denominator
        except ValueError:
            pass
    # Strelka2 SNVs encode tier-1/tier-2 nucleotide counts in AU/CU/GU/TU.
    # Use tier-1 counts and reconstruct source-build allele labels after
    # liftover.  This is essential for reverse-complemented/swapped records.
    if ref and alt and all(field in data for field in ("AU", "CU", "GU", "TU")):
        source_ref, source_alt = source_alleles_after_liftover(
            ref, alt, info_values or {}, info_flags or set()
        )
        try:
            counts = {
                base: float(data[base + "U"].split(",")[0])
                for base in "ACGT"
            }
            denominator = sum(counts.values())
            if denominator > 0 and source_alt in counts:
                return counts[source_alt] / denominator
        except (ValueError, IndexError):
            pass
    return None


def choose_sample(samples, requested):
    if requested in samples:
        return samples.index(requested)
    aliases = {requested.lower().replace("_", ""), "d5lcl", "lcl5", "d5"}
    for index, sample in enumerate(samples):
        normalized = sample.lower().replace("_", "")
        if normalized in aliases:
            return index
    if len(samples) == 1:
        return 0
    raise ValueError(f"cannot identify {requested!r} among VCF samples {samples}")


def parse_stream(handle, requested_sample, truth_keys, collect_pass,
                 exclude_swapped=False):
    samples = []
    sample_index = None
    filters = Counter()
    records = 0
    snv_alleles = 0
    pass_keys = set()
    pass_rows = {}
    pass_snv_total = 0
    pass_snv_swapped = 0
    truth_evidence = {}
    duplicate_snv_keys = 0
    seen_snv = set()
    for line in handle:
        if line.startswith("##"):
            continue
        if line.startswith("#CHROM"):
            samples = line.rstrip("\n").split("\t")[9:]
            sample_index = choose_sample(samples, requested_sample)
            continue
        if line.startswith("#") or not line.strip():
            continue
        fields = line.rstrip("\n").split("\t")
        if len(fields) < 8:
            raise ValueError("malformed VCF record")
        records += 1
        chrom, pos, ref = fields[0], fields[1], fields[3]
        alts = fields[4].split(",")
        filter_value = fields[6]
        filters[filter_value] += 1
        info_values, info_flags = parse_info(fields[7])
        format_text = fields[8] if len(fields) > 8 else ""
        sample_text = (
            fields[9 + sample_index]
            if sample_index is not None and len(fields) > 9 + sample_index else None
        )
        for alt_index, alt in enumerate(alts):
            if len(ref) != 1 or len(alt) != 1 or alt in {".", "*"}:
                continue
            snv_alleles += 1
            key = variant_key(chrom, pos, ref, alt)
            if key in seen_snv:
                duplicate_snv_keys += 1
            seen_snv.add(key)
            vaf = allele_vaf(
                format_text, sample_text, alt_index, ref=ref, alt=alt,
                info_values=info_values, info_flags=info_flags,
            )
            is_swapped = "SwappedAlleles" in info_flags
            is_reverse = "ReverseComplementedAlleles" in info_flags
            if filter_value == "PASS":
                pass_snv_total += 1
                if is_swapped:
                    pass_snv_swapped += 1
            if key in truth_keys:
                current = truth_evidence.setdefault(
                    key,
                    {"raw_present": 1, "pass_record_present": 0,
                     "pass_present": 0, "filters": set(), "vaf": None,
                     "qual": fields[5], "swapped_alleles": 0,
                     "reverse_complemented_alleles": 0},
                )
                current["filters"].add(filter_value)
                current["swapped_alleles"] = max(
                    current["swapped_alleles"], int(is_swapped)
                )
                current["reverse_complemented_alleles"] = max(
                    current["reverse_complemented_alleles"], int(is_reverse)
                )
                if current["vaf"] is None and vaf is not None:
                    current["vaf"] = vaf
                if filter_value == "PASS":
                    current["pass_record_present"] = 1
                    if not (exclude_swapped and is_swapped):
                        current["pass_present"] = 1
                    if vaf is not None:
                        current["vaf"] = vaf
            if (collect_pass and filter_value == "PASS"
                    and not (exclude_swapped and is_swapped)):
                pass_keys.add(key)
                pass_rows[key] = {
                    "variant_id": key, "chrom": canon_contig(chrom), "pos": pos,
                    "ref": ref.upper(), "alt": alt.upper(), "filter": filter_value,
                    "vaf": "NA" if vaf is None else f"{vaf:.8f}",
                    "swapped_alleles": int(is_swapped),
                    "reverse_complemented_alleles": int(is_reverse),
                }
    for evidence in truth_evidence.values():
        evidence["filters"] = ",".join(sorted(evidence["filters"]))
    return {
        "samples": samples,
        "records": records,
        "snv_alleles": snv_alleles,
        "filters": filters,
        "pass_keys": pass_keys,
        "pass_rows": pass_rows,
        "pass_snv_total": pass_snv_total,
        "pass_snv_swapped": pass_snv_swapped,
        "truth_evidence": truth_evidence,
        "duplicate_snv_keys": duplicate_snv_keys,
    }


def bed_identity(path):
    intervals = 0
    base_pairs = 0
    last_chrom = None
    last_end = -1
    with open(path) as handle:
        for line_number, line in enumerate(handle, 1):
            if not line.strip() or line.startswith(("#", "track", "browser")):
                continue
            fields = line.rstrip("\n").split("\t")
            if len(fields) < 3:
                raise ValueError(f"invalid BED line {line_number}")
            chrom, start, end = fields[0], int(fields[1]), int(fields[2])
            if start < 0 or end <= start:
                raise ValueError(f"invalid BED coordinates at line {line_number}")
            if chrom == last_chrom and start < last_end:
                raise ValueError(f"overlapping or unsorted BED at line {line_number}")
            last_chrom, last_end = chrom, end
            intervals += 1
            base_pairs += end - start
    return intervals, base_pairs


def pass_keys_in_bed(pass_rows, bed_path):
    """Return PASS SNV keys whose 1-bp spans overlap the sorted BED.

    The pass set is small enough to keep in memory.  A chromosome-wise sweep is
    substantially faster than issuing 11 million indexed region queries.
    """
    by_chrom = defaultdict(list)
    for key, row in pass_rows.items():
        by_chrom[row["chrom"]].append((int(row["pos"]) - 1, key))
    for chrom in by_chrom:
        by_chrom[chrom].sort()
    indices = defaultdict(int)
    overlaps = set()
    with open(bed_path) as handle:
        for line in handle:
            if not line.strip() or line.startswith(("#", "track", "browser")):
                continue
            chrom, start_text, end_text = line.rstrip("\n").split("\t")[:3]
            values = by_chrom.get(canon_contig(chrom))
            if not values:
                continue
            start, end = int(start_text), int(end_text)
            index = indices[canon_contig(chrom)]
            while index < len(values) and values[index][0] < start:
                index += 1
            while index < len(values) and values[index][0] < end:
                overlaps.add(values[index][1])
                index += 1
            indices[canon_contig(chrom)] = index
    return overlaps


def subset_memberships(row):
    result = []
    release = row["release_layer"]
    if row["final_igv_disposition"] == "IGV_PASS":
        result.append("ALL_POSITIVE_MEMBERSHIP")
    if release.startswith("PRIMARY_"):
        result.append("PRIMARY_MEMBERSHIP")
        if row["scoring_eligible"] == "1":
            result.append("PRIMARY_SCORING")
    if release == "PRIMARY_REFERENCE_ROBUST":
        result.append("PRIMARY_REFERENCE_ROBUST_MEMBERSHIP")
    if release == "PRIMARY_FAMILY_RESOLVED_PRIVATE":
        result.append("PRIMARY_FAMILY_RESOLVED_MEMBERSHIP")
    if release == "EXTENSION_LINEAR_SPECIFIC":
        result.append("EXTENSION_GRCH38_ELIGIBLE_MEMBERSHIP")
    if release == "EXTENSION_PANGENOME_RESCUED":
        result.append("EXTENSION_GRAPH_ELIGIBLE_MEMBERSHIP")
    if release == "EXCLUDED_HOLD":
        result.append("HOLD")
    if release == "EXCLUDED_ARTIFACT":
        result.append("ARTIFACT")
    if release.startswith("PRIMARY_") and row["scoring_eligible"] == "1":
        result.append("PRIMARY_SCORING__" + row["smaht_context_final"])
        result.append("PRIMARY_SCORING__" + row["copy_state_final"])
    return result


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--manifest", required=True)
    parser.add_argument("--truth", required=True)
    parser.add_argument("--bed", required=True)
    parser.add_argument("--bcftools", default="bcftools")
    parser.add_argument("--output", required=True)
    args = parser.parse_args()

    output = Path(args.output)
    if output.exists():
        raise SystemExit(f"refusing to overwrite {output}")
    for directory in ("00_contract", "01_qc", "02_tables", "03_evidence", "04_release_gate"):
        (output / directory).mkdir(parents=True, exist_ok=True)

    manifest = read_tsv(args.manifest)
    truth_rows = read_tsv(args.truth)
    required_manifest = {
        "callset_id", "platform", "caller", "reference", "mode", "normal",
        "tumor_depth", "vcf_path", "sample",
    }
    if not manifest or required_manifest - set(manifest[0]):
        raise SystemExit("manifest is empty or missing fields")
    truth_by_key = {row["variant_id"]: row for row in truth_rows}
    if len(truth_by_key) != 1613:
        raise SystemExit(f"expected 1,613 frozen registry rows, observed {len(truth_by_key)}")
    subsets = defaultdict(list)
    for row in truth_rows:
        for subset in subset_memberships(row):
            subsets[subset].append(row)
    if len(subsets["PRIMARY_SCORING"]) != 1192:
        raise SystemExit(f"expected 1,192 primary scoring loci, observed {len(subsets['PRIMARY_SCORING'])}")
    if len(subsets["ALL_POSITIVE_MEMBERSHIP"]) != 1595:
        raise SystemExit(f"expected 1,595 positive membership loci, observed {len(subsets['ALL_POSITIVE_MEMBERSHIP'])}")
    intervals, base_pairs = bed_identity(args.bed)
    if (intervals, base_pairs) != (EXPECTED_BED_INTERVALS, EXPECTED_BED_BP):
        raise SystemExit(
            f"BED identity failure: {(intervals, base_pairs)} != "
            f"{(EXPECTED_BED_INTERVALS, EXPECTED_BED_BP)}"
        )

    truth_regions = output / "00_contract" / "frozen_registry_1613.regions.bed"
    chrom_order = {f"chr{i}": i for i in range(1, 23)}
    chrom_order.update({"chrX": 23, "chrY": 24, "chrM": 25})
    with open(truth_regions, "w") as handle:
        for row in sorted(
            truth_rows,
            key=lambda value: (chrom_order.get(canon_contig(value["chrom"]), 999), int(value["pos"])),
        ):
            handle.write(
                f"{canon_contig(row['chrom'])}\t{int(row['pos']) - 1}\t{int(row['pos'])}\n"
            )

    summary_rows = []
    stratified_rows = []
    matrix_rows = []
    query_only_rows = []
    qc_rows = []
    for callset in manifest:
        vcf = Path(callset["vcf_path"])
        if not vcf.is_file() or vcf.stat().st_size == 0:
            raise SystemExit(f"missing VCF: {vcf}")
        index = next((Path(str(vcf) + suffix) for suffix in (".tbi", ".csi") if Path(str(vcf) + suffix).is_file()), None)
        if index is None:
            raise SystemExit(f"missing VCF index: {vcf}")
        pass_process = subprocess.Popen(
            [args.bcftools, "view", "-f", "PASS", "-v", "snps", "-Ov", str(vcf)],
            stdout=subprocess.PIPE, stderr=subprocess.PIPE, text=True,
        )
        exclude_swapped = callset.get("exclude_swapped", "0") == "1"
        pass_scan = parse_stream(
            pass_process.stdout, callset["sample"], set(truth_by_key),
            collect_pass=True, exclude_swapped=exclude_swapped,
        )
        pass_stderr = pass_process.stderr.read()
        if pass_process.wait():
            raise SystemExit(
                f"bcftools PASS extraction failed for {callset['callset_id']}: {pass_stderr[-2000:]}"
            )
        raw_process = subprocess.Popen(
            [args.bcftools, "view", "-R", str(truth_regions), "-Ov", str(vcf)],
            stdout=subprocess.PIPE, stderr=subprocess.PIPE, text=True,
        )
        raw_scan = parse_stream(
            raw_process.stdout, callset["sample"], set(truth_by_key),
            collect_pass=False, exclude_swapped=exclude_swapped,
        )
        raw_stderr = raw_process.stderr.read()
        if raw_process.wait():
            raise SystemExit(
                f"bcftools truth extraction failed for {callset['callset_id']}: {raw_stderr[-2000:]}"
            )
        whole = {
            "samples": raw_scan["samples"] or pass_scan["samples"],
            "records": int(subprocess.check_output(
                [args.bcftools, "index", "-n", str(vcf)], text=True
            ).strip()),
            "snv_alleles": "NOT_ENUMERATED",
            "filters": raw_scan["filters"],
            "pass_keys": pass_scan["pass_keys"],
            "pass_rows": pass_scan["pass_rows"],
            "pass_snv_total": pass_scan["pass_snv_total"],
            "pass_snv_swapped": pass_scan["pass_snv_swapped"],
            "truth_evidence": raw_scan["truth_evidence"],
            "duplicate_snv_keys": raw_scan["duplicate_snv_keys"],
        }
        in_bed_keys = pass_keys_in_bed(whole["pass_rows"], args.bed)
        in_bed_rows = {key: whole["pass_rows"][key] for key in in_bed_keys}

        strict_total = len(whole["pass_keys"])
        strict_in_bed = len(in_bed_keys)
        primary_keys = {row["variant_id"] for row in subsets["PRIMARY_SCORING"]}
        positive_keys = {row["variant_id"] for row in subsets["ALL_POSITIVE_MEMBERSHIP"]}
        supported = in_bed_keys & primary_keys
        raw_supported = set(whole["truth_evidence"]) & primary_keys
        positive_supported = whole["pass_keys"] & positive_keys
        query_only = in_bed_keys - primary_keys
        query_only_band = {
            key for key in query_only
            if in_bed_rows[key]["vaf"] != "NA"
            and 0.05 <= float(in_bed_rows[key]["vaf"]) <= 0.30
        }
        proportion, low, high = wilson(len(supported), len(primary_keys))
        supported_vaf = [whole["truth_evidence"][key]["vaf"] for key in supported]
        summary_rows.append({
            **callset,
            "primary_supported": len(supported),
            "primary_denominator": len(primary_keys),
            "primary_recovery": proportion,
            "primary_wilson95_low": low,
            "primary_wilson95_high": high,
            "primary_raw_exact_present": len(raw_supported),
            "positive_membership_supported": len(positive_supported),
            "positive_membership_denominator": len(positive_keys),
            "pass_snv_genomewide": strict_total,
            "pass_snv_genomewide_before_swapped_exclusion": whole["pass_snv_total"],
            "pass_snv_swapped_excluded": whole["pass_snv_swapped"] if exclude_swapped else 0,
            "pass_snv_in_bed": strict_in_bed,
            "query_only_in_bed": len(query_only),
            "query_only_5_30_vaf": len(query_only_band),
            **summarize_vaf(supported_vaf),
        })

        for subset_name in sorted(subsets):
            subset_keys = {row["variant_id"] for row in subsets[subset_name]}
            pass_n = len(whole["pass_keys"] & subset_keys)
            raw_n = len(set(whole["truth_evidence"]) & subset_keys)
            fraction, ci_low, ci_high = wilson(pass_n, len(subset_keys))
            stratified_rows.append({
                "callset_id": callset["callset_id"], "subset": subset_name,
                "pass_recovered": pass_n, "raw_exact_present": raw_n,
                "denominator": len(subset_keys), "pass_recovery": fraction,
                "wilson95_low": ci_low, "wilson95_high": ci_high,
            })

        for truth in truth_rows:
            evidence = whole["truth_evidence"].get(truth["variant_id"])
            matrix_rows.append({
                "callset_id": callset["callset_id"],
                "variant_id": truth["variant_id"], "chrom": truth["chrom"],
                "pos": truth["pos"], "ref": truth["ref"], "alt": truth["alt"],
                "release_layer": truth["release_layer"],
                "scoring_eligible": truth["scoring_eligible"],
                "smaht_context_final": truth["smaht_context_final"],
                "copy_state_final": truth["copy_state_final"],
                "raw_present": int(evidence is not None),
                "pass_record_present": int(
                    evidence is not None and evidence["pass_record_present"]
                ),
                "pass_present": int(evidence is not None and evidence["pass_present"]),
                "swapped_alleles": 0 if evidence is None else evidence["swapped_alleles"],
                "reverse_complemented_alleles": (
                    0 if evidence is None else evidence["reverse_complemented_alleles"]
                ),
                "filter_values": "" if evidence is None else evidence["filters"],
                "vaf": "NA" if evidence is None or evidence["vaf"] is None else f"{evidence['vaf']:.8f}",
                "qual": "NA" if evidence is None else evidence["qual"],
            })
        for key in sorted(query_only):
            query_only_rows.append({
                "callset_id": callset["callset_id"],
                **in_bed_rows[key],
                "in_5_30_vaf_band": int(key in query_only_band),
                "interpretation": "QUERY_ONLY_NOT_AUTOMATIC_FALSE_POSITIVE",
            })
        qc_rows.append({
            "callset_id": callset["callset_id"], "vcf_path": str(vcf),
            "index_path": str(index), "vcf_bytes": vcf.stat().st_size,
            "vcf_sha256": sha256(vcf), "index_sha256": sha256(index),
            "header_samples": ",".join(whole["samples"]),
            "records": whole["records"], "snv_alleles": whole["snv_alleles"],
            "pass_snv_unique": strict_total,
            "pass_snv_before_swapped_exclusion": whole["pass_snv_total"],
            "pass_snv_swapped_excluded": whole["pass_snv_swapped"] if exclude_swapped else 0,
            "duplicate_snv_keys": whole["duplicate_snv_keys"],
            "filter_counts": ",".join(f"{key}:{value}" for key, value in whole["filters"].most_common()),
        })
        print(
            f"CALLSET_DONE={callset['callset_id']} supported={len(supported)}/1192 "
            f"raw={len(raw_supported)}/1192 pass={strict_total} extras={len(query_only)}"
        )

    write_tsv(output / "02_tables" / "validation_summary.tsv", summary_rows, list(summary_rows[0]))
    write_tsv(output / "02_tables" / "validation_stratified.tsv", stratified_rows, list(stratified_rows[0]))
    write_tsv(output / "03_evidence" / "truth_by_callset.tsv", matrix_rows, list(matrix_rows[0]))
    query_fields = [
        "callset_id", "variant_id", "chrom", "pos", "ref", "alt", "filter",
        "vaf", "swapped_alleles", "reverse_complemented_alleles",
        "in_5_30_vaf_band", "interpretation",
    ]
    write_tsv(output / "03_evidence" / "query_only_pass_in_bed.tsv", query_only_rows, query_fields)
    write_tsv(output / "01_qc" / "callset_qc.tsv", qc_rows, list(qc_rows[0]))
    write_tsv(output / "00_contract" / "input_manifest.tsv", manifest, list(manifest[0]))
    contract_rows = [
        {"item": "truth_state", "value": "FROZEN_NONFEEDBACK"},
        {"item": "formal_denominator", "value": "1192_PRIMARY_SCORING_SNVS"},
        {"item": "scoring_region", "value": "2140707721_BP_FROZEN_BED"},
        {"item": "variant_match", "value": "EXACT_CHROM_POS_REF_ALT"},
        {"item": "strict_recovery", "value": "FILTER_PASS"},
        {"item": "liftover_swapped_alleles", "value": "EXCLUDED_IF_MANIFEST_FLAGGED"},
        {"item": "raw_presence", "value": "DIAGNOSTIC_ONLY"},
        {"item": "query_only", "value": "NOT_AUTOMATIC_FALSE_POSITIVE"},
        {"item": "precision_f1", "value": "PROHIBITED_WITHOUT_ADJUDICATED_NEGATIVE_UNIVERSE"},
    ]
    write_tsv(output / "00_contract" / "scientific_contract.tsv", contract_rows, ["item", "value"])
    status_rows = [
        {"metric": "status", "value": "PASS"},
        {"metric": "callsets", "value": str(len(manifest))},
        {"metric": "truth_registry_rows", "value": str(len(truth_rows))},
        {"metric": "primary_scoring_loci", "value": str(len(subsets["PRIMARY_SCORING"]))},
        {"metric": "positive_membership_loci", "value": str(len(subsets["ALL_POSITIVE_MEMBERSHIP"]))},
        {"metric": "bed_intervals", "value": str(intervals)},
        {"metric": "bed_bp", "value": str(base_pairs)},
        {"metric": "truth_feedback", "value": "PROHIBITED"},
        {"metric": "precision_f1_claim", "value": "PROHIBITED"},
    ]
    write_tsv(output / "04_release_gate" / "STATUS.tsv", status_rows, ["metric", "value"])
    files = sorted(path for path in output.rglob("*") if path.is_file() and path.name != "outputs.sha256")
    with open(output / "04_release_gate" / "outputs.sha256", "w") as handle:
        for path in files:
            handle.write(f"{sha256(path)}  {path.relative_to(output)}\n")
    print(f"NEW_D5_INDEPENDENT_VALIDATION=PASS output={output}")


if __name__ == "__main__":
    main()
