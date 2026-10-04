#!/usr/bin/env python3
from __future__ import annotations

import argparse
import bisect
import csv
import gzip
import os
from collections import defaultdict
from pathlib import Path
from typing import Any

try:
    import pysam
except ImportError:  # Allows CI/decision-tree tests when no germline VCF is configured.
    pysam = None

from common import (exact_one_sided_ci, load_config, open_text, read_tsv,
                    unresolved_env, variant_type_in_scope, write_tsv)


PLATFORMS = ("NGS", "TGS")


def platform_state(summary: dict[str, float | int], minimum_depth: int,
                   minimum_alt: int, lower_boundary: float) -> str:
    """Classify one independent platform without borrowing another platform's reads."""
    depth = int(summary["depth"])
    alt = int(summary["alt"])
    if depth < minimum_depth:
        return "LOW_COVERAGE"
    if alt == 0:
        return "NO_ALT"
    if alt >= minimum_alt and float(summary["lower"]) >= lower_boundary:
        return "SUPPORTED"
    return "WEAK"


def paired_platform_status(states: dict[str, str], summaries: dict[str, dict[str, float | int]],
                           pooled: dict[str, float | int], absent_boundary: float,
                           present_boundary: float, max_vaf_delta: float) -> str:
    """Resolve an NGS/HiFi family state while retaining platform discordance.

    The pooled CI is used only after platform-specific states are known.  Thus a
    strong NGS signal and zero HiFi alternate reads can never be promoted to a
    shared event merely by pooling their depths.
    """
    supported = [p for p in PLATFORMS if states[p] == "SUPPORTED"]
    low_coverage = [p for p in PLATFORMS if states[p] == "LOW_COVERAGE"]
    if low_coverage:
        return "LOW_COVERAGE"
    if len(supported) == 2:
        delta = abs(float(summaries["NGS"]["vaf"]) - float(summaries["TGS"]["vaf"]))
        if delta > max_vaf_delta:
            return "PLATFORM_VAF_DISCORDANT"
        if float(pooled["lower"]) >= present_boundary:
            return "PRESENT_BOTH_PLATFORMS"
        return "SUPPORTED_BELOW_PRIMARY_SCOPE"
    if len(supported) == 1:
        return "PLATFORM_DISCORDANT"
    if float(pooled["upper"]) <= absent_boundary:
        return "ABSENT"
    return "ABSENCE_UNCERTAIN"


def relative_scope_status(
    states: dict[str, str],
    summaries: dict[str, dict[str, float | int]],
    pooled: dict[str, float | int],
    strict_negative_boundary: float,
    benchmark_scope_boundary: float,
    max_vaf_delta: float,
) -> str:
    """Classify a relative without using the 2% negative rule as a truth gate.

    The return value deliberately distinguishes the HG002-style confidence
    zones.  ``STRICT_NEGATIVE`` (upper CI <=2%) is suitable for confident
    negative BED space. ``BELOW_BENCHMARK_SCOPE`` (upper CI <5%) establishes
    only that the relative is outside this benchmark's positive scope.  It is
    sufficient for a private-within-scope family annotation but is not a
    claim of biological absence.  Positive/discordant signals remain explicit.
    """
    supported = [platform for platform in PLATFORMS if states[platform] == "SUPPORTED"]
    low_coverage = [
        platform for platform in PLATFORMS if states[platform] == "LOW_COVERAGE"
    ]
    upper = float(pooled["upper"])
    lower = float(pooled["lower"])
    if len(supported) == 2:
        delta = abs(float(summaries["NGS"]["vaf"]) - float(summaries["TGS"]["vaf"]))
        if delta > max_vaf_delta:
            return "PLATFORM_VAF_DISCORDANT"
        if lower >= benchmark_scope_boundary:
            return "PRESENT_IN_BENCHMARK_SCOPE"
        return "LOW_LEVEL_BOTH_PLATFORMS"
    if len(supported) == 1:
        return (
            "LOW_LEVEL_SINGLE_PLATFORM"
            if upper < benchmark_scope_boundary
            else "PLATFORM_DISCORDANT"
        )
    if upper <= strict_negative_boundary:
        return "STRICT_NEGATIVE"
    if upper < benchmark_scope_boundary:
        return "BELOW_BENCHMARK_SCOPE"
    if low_coverage:
        return "LOW_COVERAGE_UNRESOLVED"
    return "SCOPE_UNRESOLVED"


def reference_arm_audit(rows: list[dict[str, Any]], sample: str, minimum_alt: int,
                        minimum_depth: dict[str, int]) -> tuple[str, str, str]:
    """Report, but never vote across, reference arms generated from the same reads."""
    entries: list[str] = []
    discordant: list[str] = []
    by_platform: dict[str, list[tuple[str, int, int, float]]] = defaultdict(list)
    for row in rows:
        if row["sample"] != sample:
            continue
        platform = row["platform"]
        depth = int(row["ref_count"]) + int(row["alt_count"])
        alt = int(row["alt_count"])
        vaf = alt / depth if depth else 0.0
        arm = row["reference_arm"]
        by_platform[platform].append((arm, alt, depth, vaf))
        entries.append(f"{platform}:{arm}:AD={alt}:DP={depth}:VAF={vaf:.8g}")
    for platform, values in by_platform.items():
        adequate = [x for x in values if x[2] >= minimum_depth[platform]]
        if not adequate:
            continue
        support = {arm: alt >= minimum_alt for arm, alt, _, _ in adequate}
        if len(set(support.values())) > 1:
            discordant.append(
                f"{platform}:" + ",".join(f"{arm}={'SUPPORT' if state else 'NO_SUPPORT'}"
                                            for arm, state in sorted(support.items()))
            )
    status = "DISCORDANT" if discordant else "CONSISTENT_OR_SINGLE_ARM"
    return status, ";".join(sorted(entries)), ";".join(sorted(discordant))


def review_metadata(classification: str, endpoint: str) -> tuple[str, str]:
    if endpoint == "INCLUDE_CANDIDATE_VCF":
        return "PRIMARY_PRIVATE", "HIGH"
    if "PLATFORM_DISCORDANT" in classification or "PLATFORM_VAF_DISCORDANT" in classification:
        return "PLATFORM_DISCORDANT", "HIGH"
    if classification == "TWIN_SHARED_NONPARENTAL":
        return "SHARED_NONPARENTAL", "MEDIUM"
    if classification in {
        "COTWIN_SUPPORTED_BELOW_PRIMARY_SCOPE", "COTWIN_ABSENCE_UNCERTAIN",
        "PARENT_ABSENCE_UNCERTAIN", "PARENT_LOW_LEVEL_SUPPORTED_REVIEW",
    }:
        return "FAMILY_UNCERTAIN", "MEDIUM"
    if classification in {
        "HIGH_VAF_PRIVATE_REVIEW", "PARENT_SUPPORTED_REVIEW",
        "PARENT_ALLELE_MATCH_REVIEW",
    }:
        return "HIGH_VAF_OR_PARENT", "MEDIUM"
    return "NOT_ACTIONABLE", "NONE"


class RegionIndex:
    def __init__(self, path: str):
        self.starts: dict[str, list[int]] = defaultdict(list)
        self.ends: dict[str, list[int]] = defaultdict(list)
        self.available = bool(path and not unresolved_env(path) and Path(path).is_file())
        if not self.available:
            return
        opener = gzip.open if path.endswith(".gz") else open
        by_chrom: dict[str, list[tuple[int, int]]] = defaultdict(list)
        with opener(path, "rt") as handle:
            for line in handle:
                if not line.strip() or line.startswith("#") or line.startswith("track"):
                    continue
                fields = line.rstrip().split("\t")
                by_chrom[fields[0]].append((int(fields[1]), int(fields[2])))
        for chrom, intervals in by_chrom.items():
            intervals.sort()
            self.starts[chrom] = [x[0] for x in intervals]
            self.ends[chrom] = [x[1] for x in intervals]

    def contains(self, chrom: str, pos1: int) -> bool:
        if not self.available or chrom not in self.starts:
            return False
        pos0 = pos1 - 1
        i = bisect.bisect_right(self.starts[chrom], pos0) - 1
        return i >= 0 and pos0 < self.ends[chrom][i]


class GermlineIndex:
    def __init__(self, path: str):
        self.available = bool(path and not unresolved_env(path) and Path(path).is_file())
        if self.available and pysam is None:
            raise RuntimeError("pysam is required when germline_truth_vcfs is configured")
        self.vcf = pysam.VariantFile(path) if self.available else None

    def query(self, chrom: str, pos: int, ref: str, alt: str, flank: int = 50) -> tuple[bool, bool]:
        if not self.vcf:
            return False, False
        exact = False
        nearby_indel = False
        try:
            records = self.vcf.fetch(chrom, max(0, pos - 1 - flank), pos + len(ref) + flank)
            for rec in records:
                for germ_alt in rec.alts or []:
                    if rec.pos == pos and rec.ref == ref and germ_alt == alt:
                        exact = True
                    if len(rec.ref) != len(germ_alt):
                        nearby_indel = True
        except (ValueError, OSError):
            pass
        return exact, nearby_indel


def ci_summary(rows: list[dict[str, Any]], confidence: float) -> dict[str, float | int]:
    ref = sum(int(x["ref_count"]) for x in rows)
    alt = sum(int(x["alt_count"]) for x in rows)
    n = ref + alt
    low, high = exact_one_sided_ci(alt, n, confidence)
    return {"ref": ref, "alt": alt, "depth": n, "vaf": alt / n if n else 0.0,
            "lower": low, "upper": high}


def fmt(value: float) -> str:
    return f"{value:.8g}"


def reference_arm_vafs(rows: list[dict[str, Any]], sample: str) -> tuple[str, dict[str, float]]:
    values: dict[str, float] = {}
    for row in rows:
        if row["sample"] != sample:
            continue
        depth = int(row["ref_count"]) + int(row["alt_count"])
        values[f"{row['platform']}:{row['reference_arm']}"] = int(row["alt_count"]) / depth if depth else 0.0
    encoded = ";".join(f"{key}={value:.8g}" for key, value in sorted(values.items()))
    return encoded, values


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--config", required=True)
    parser.add_argument("--evidence", required=True)
    parser.add_argument("--provenance", required=True)
    parser.add_argument("--output", required=True)
    parser.add_argument("--manual-sheet", required=True)
    args = parser.parse_args()

    config = load_config(args.config)
    children = config["project"]["children"]
    parents = config["project"]["parents"]
    thresholds = config["thresholds"]
    pooled_conf = float(thresholds["pooled_confidence"])
    platform_conf = float(thresholds["platform_confidence"])
    present = float(thresholds["benchmark_scope_lower_ci"])
    absent = float(thresholds["strict_negative_upper_ci"])
    screen = float(thresholds["screen_upper_ci"])
    vaf_max = float(thresholds["primary_vaf_max"])
    min_alt = int(thresholds["min_alt_per_platform"])
    min_depth = {"NGS": int(thresholds["min_depth_ngs"]),
                 "TGS": int(thresholds["min_depth_tgs"])}

    resources = config["resources"]
    easy = RegionIndex(resources.get("easy_to_map_bed", ""))
    difficult = RegionIndex(resources.get("difficult_bed", ""))
    extreme = RegionIndex(resources.get("extreme_bed", ""))
    homopolymer = RegionIndex(resources.get("homopolymer_bed", ""))
    germline_paths = resources["germline_truth_vcfs"]
    germlines = {sample: GermlineIndex(path) for sample, path in germline_paths.items()}
    empty_germline = GermlineIndex("")

    evidence: dict[str, list[dict[str, Any]]] = defaultdict(list)
    with open_text(args.evidence, "rt") as handle:
        for row in csv.DictReader(handle, delimiter="\t"):
            for key in ["ref_count", "alt_count", "other_count", "usable_depth", "allelic_depth",
                        "alt_fwd", "alt_rev"]:
                row[key] = int(row[key])
            row["ci_primary"] = row["ci_primary"] == "1"
            evidence[row["variant_id"]].append(row)

    provenance: dict[str, list[dict[str, str]]] = defaultdict(list)
    with open_text(args.provenance, "rt") as handle:
        for row in csv.DictReader(handle, delimiter="\t"):
            provenance[row["variant_id"]].append(row)

    output_rows: list[dict[str, Any]] = []
    for variant_id, ev_rows in evidence.items():
        first = ev_rows[0]
        chrom, pos, ref, alt = first["chrom"], int(first["pos"]), first["ref"], first["alt"]
        for target in children:
            twin = children[1] if target == children[0] else children[0]
            primary = [x for x in ev_rows if x["ci_primary"]]
            by_sample_platform: dict[tuple[str, str], list[dict[str, Any]]] = defaultdict(list)
            for row in primary:
                by_sample_platform[(row["sample"], row["platform"])].append(row)
            duplicate_primary = [k for k, v in by_sample_platform.items() if len(v) > 1]
            if duplicate_primary:
                raise RuntimeError(f"multiple ci_primary BAMs would double-count reads at {variant_id}: {duplicate_primary}")

            target_platform = {p: ci_summary(by_sample_platform.get((target, p), []), platform_conf)
                               for p in PLATFORMS}
            twin_platform = {p: ci_summary(by_sample_platform.get((twin, p), []), platform_conf)
                             for p in PLATFORMS}
            parent_platform = {
                parent: {p: ci_summary(by_sample_platform.get((parent, p), []), platform_conf)
                         for p in PLATFORMS}
                for parent in parents
            }
            target_pool = ci_summary([x for x in primary if x["sample"] == target], pooled_conf)
            twin_pool = ci_summary([x for x in primary if x["sample"] == twin], pooled_conf)
            parent_pool = {p: ci_summary([x for x in primary if x["sample"] == p], pooled_conf)
                           for p in parents}
            family_platform_lower = float(thresholds["family_platform_lower_ci"])
            max_platform_delta = float(thresholds["max_cross_platform_vaf_delta"])
            target_platform_states = {
                p: platform_state(target_platform[p], min_depth[p], min_alt,
                                  float(thresholds["platform_lower_ci_easy"]))
                for p in PLATFORMS
            }
            twin_platform_states = {
                p: platform_state(twin_platform[p], min_depth[p], min_alt, family_platform_lower)
                for p in PLATFORMS
            }
            twin_status = paired_platform_status(
                twin_platform_states, twin_platform, twin_pool, absent, present,
                max_platform_delta,
            )
            parent_platform_states = {
                parent: {
                    p: platform_state(parent_platform[parent][p], min_depth[p], min_alt,
                                      family_platform_lower)
                    for p in PLATFORMS
                }
                for parent in parents
            }
            parent_status = {
                parent: paired_platform_status(
                    parent_platform_states[parent], parent_platform[parent],
                    parent_pool[parent], absent, present, max_platform_delta,
                )
                for parent in parents
            }

            target_prov = [x for x in provenance.get(variant_id, []) if x["target_sample"] == target]
            called_arms = sorted({x["reference_arm"] for x in target_prov})
            called_platforms = sorted({x["platform"] for x in target_prov})
            pass_sets = sorted({x["dataset_id"] for x in target_prov if x["pass"] == "1"})
            non_primary_support = sorted({x["reference_arm"] for x in ev_rows
                                          if not x["ci_primary"] and x["sample"] == target and x["alt_count"] >= min_alt})
            arm_vaf_text, arm_vafs = reference_arm_vafs(ev_rows, target)
            ngs_arm_vafs = [v for k, v in arm_vafs.items() if k.startswith("NGS:")]
            tgs_arm_vafs = [v for k, v in arm_vafs.items() if k.startswith("TGS:")]
            ngs_arm_range = max(ngs_arm_vafs) - min(ngs_arm_vafs) if ngs_arm_vafs else 0.0
            tgs_arm_range = max(tgs_arm_vafs) - min(tgs_arm_vafs) if tgs_arm_vafs else 0.0
            reference_arm_status, reference_arm_evidence, reference_arm_discordance = reference_arm_audit(
                ev_rows, target, min_alt, min_depth
            )

            is_easy = easy.contains(chrom, pos)
            is_difficult = difficult.contains(chrom, pos)
            is_extreme = extreme.contains(chrom, pos)
            is_homopolymer = homopolymer.contains(chrom, pos)
            context = (
                "EASY" if is_easy else
                "DIFFICULT" if is_difficult else
                "EXTREME" if is_extreme else
                "UNKNOWN"
            )
            germline_evidence = {
                sample: germlines.get(sample, empty_germline).query(chrom, pos, ref, alt)
                for sample in [*children, *parents]
            }
            target_germline = germline_evidence[target][0]
            cotwin_germline = germline_evidence[twin][0]
            parent_germline = {sample: germline_evidence[sample][0] for sample in parents}
            near_germline_indel = any(value[1] for value in germline_evidence.values())
            endpoint = "EXCLUDE_VCF_AND_BED"
            classification = "UNRESOLVED"
            reason = ""

            if not variant_type_in_scope(first["type"], config):
                classification, reason = "OUT_OF_SCOPE_VARIANT_TYPE", "allele type is outside the configured formal benchmark scope"
            elif first["type"] not in {"SNV", "INS", "DEL"}:
                classification, reason = "COMPLEX_ALLELE_REVIEW", "pileup counter supports only normalized SNV/simple indel"
            elif is_extreme:
                classification, reason = "EXTREME_REGION_UNBENCHMARKABLE", "SMaHT extreme regions are outside the formal low-VAF benchmark BED"
            elif target_germline:
                endpoint, classification, reason = "EXCLUDE_VCF_KEEP_BED", "TARGET_GERMLINE_TRUTH", "exact match to target-sample Quartet germline truth"
            elif cotwin_germline:
                endpoint, classification, reason = "EXCLUDE_VCF_KEEP_BED", "COTWIN_GERMLINE_TRUTH", "exact match to co-twin germline truth; not twin-private"
            elif near_germline_indel:
                classification, reason = "GERMLINE_INDEL_NEARBY", "nearby germline indel can alter representation"
            elif any(target_platform[p]["depth"] < min_depth[p] for p in PLATFORMS):
                classification, reason = "LOW_COVERAGE", "target depth below configured platform minimum"
            elif target_pool["upper"] <= screen:
                endpoint, classification, reason = "EXCLUDE_VCF_KEEP_BED", "CONFIDENT_REFERENCE_LIKE", "target pooled upper CI is below the screen threshold"
            elif target_pool["lower"] < present:
                classification, reason = "TARGET_VAF_AMBIGUOUS", "target pooled lower CI does not establish >=5% VAF"
            elif target_pool["vaf"] > vaf_max:
                classification, reason = "HIGH_VAF_PRIVATE_REVIEW", "above primary subclonal scope; requires germline phasing and CNV review"
            elif set(target_platform_states.values()) != {"SUPPORTED"}:
                if list(target_platform_states.values()).count("SUPPORTED") == 1:
                    classification, reason = "TARGET_PLATFORM_DISCORDANT", "target allele is supported by only one independent sequencing platform"
                else:
                    classification, reason = "PLATFORM_CI_WEAK", "target allele lacks decisive evidence on both independent sequencing platforms"
            elif abs(float(target_platform["NGS"]["vaf"]) -
                     float(target_platform["TGS"]["vaf"])) > max_platform_delta:
                classification, reason = "TARGET_PLATFORM_VAF_DISCORDANT", "target NGS and HiFi VAFs differ beyond the configured review boundary"
            elif any(parent_germline.values()):
                classification, reason = "PARENT_ALLELE_MATCH_REVIEW", "same normalized allele occurs in parental germline truth; require read evidence and phasing rather than an automatic veto"
            elif any(status in {"PLATFORM_DISCORDANT", "PLATFORM_VAF_DISCORDANT"}
                     for status in parent_status.values()):
                classification, reason = "PARENT_PLATFORM_DISCORDANT", "parental NGS and HiFi evidence disagree; absence cannot be established"
            elif any(status == "PRESENT_BOTH_PLATFORMS" for status in parent_status.values()):
                classification, reason = "PARENT_SUPPORTED_REVIEW", "parental allele is supported on both sequencing platforms"
            elif any(status == "SUPPORTED_BELOW_PRIMARY_SCOPE" for status in parent_status.values()):
                classification, reason = "PARENT_LOW_LEVEL_SUPPORTED_REVIEW", "both parental platforms support the allele below the primary VAF boundary"
            elif any(status != "ABSENT" for status in parent_status.values()):
                classification, reason = "PARENT_ABSENCE_UNCERTAIN", "at least one parent is not confidently reference-like"
            elif twin_status == "PRESENT_BOTH_PLATFORMS":
                classification, reason = "TWIN_SHARED_NONPARENTAL", "present in both twins and absent in parents; biological origin is not private somatic"
            elif twin_status in {"PLATFORM_DISCORDANT", "PLATFORM_VAF_DISCORDANT"}:
                classification, reason = "COTWIN_PLATFORM_DISCORDANT", "co-twin NGS and HiFi evidence disagree; do not label the allele private or shared"
            elif twin_status == "SUPPORTED_BELOW_PRIMARY_SCOPE":
                classification, reason = "COTWIN_SUPPORTED_BELOW_PRIMARY_SCOPE", "both co-twin platforms support the allele but pooled evidence does not establish >=5% VAF"
            elif twin_status != "ABSENT":
                classification, reason = "COTWIN_ABSENCE_UNCERTAIN", "co-twin upper CI is above the absence threshold"
            else:
                if is_homopolymer and not is_easy:
                    classification, reason = "DIFFICULT_HOMOPOLYMER", "ambiguous difficult-region homopolymer"
                elif is_easy:
                    endpoint, classification, reason = "INCLUDE_CANDIDATE_VCF", "PRIVATE_SOMATIC_EASY", "target NGS and HiFi support plus parental and co-twin absence pass"
                elif is_difficult:
                    tgs = target_platform["TGS"]
                    if tgs["alt"] >= min_alt and tgs["lower"] >= float(thresholds["tgs_lower_ci_difficult"]):
                        endpoint, classification, reason = "INCLUDE_CANDIDATE_VCF", "PRIVATE_SOMATIC_DIFFICULT", "long-read lower CI passes difficult-region rule"
                    else:
                        classification, reason = "DIFFICULT_REGION_WEAK_TGS", "difficult region lacks decisive long-read support"
                else:
                    classification, reason = "CONTEXT_UNAVAILABLE", "no easy/difficult stratification assignment"

            row = {
                "variant_id": variant_id, "target": target, "cotwin": twin, "chrom": chrom,
                "pos": pos, "ref": ref, "alt": alt, "type": first["type"],
                "endpoint": endpoint, "classification": classification, "reason": reason,
                "context": context, "extreme": int(is_extreme),
                "homopolymer": int(is_homopolymer),
                "known_germline": int(target_germline or cotwin_germline),
                "target_germline_truth": int(target_germline),
                "cotwin_germline_truth": int(cotwin_germline),
                f"{parents[0]}_germline_truth": int(parent_germline[parents[0]]),
                f"{parents[1]}_germline_truth": int(parent_germline[parents[1]]),
                "near_germline_indel": int(near_germline_indel),
                "target_ref": target_pool["ref"], "target_alt": target_pool["alt"],
                "target_depth": target_pool["depth"], "target_vaf": fmt(target_pool["vaf"]),
                "target_lower99": fmt(target_pool["lower"]), "target_upper99": fmt(target_pool["upper"]),
                "ngs_alt": target_platform["NGS"]["alt"], "ngs_depth": target_platform["NGS"]["depth"],
                "ngs_vaf": fmt(target_platform["NGS"]["vaf"]),
                "ngs_lower95": fmt(target_platform["NGS"]["lower"]), "ngs_upper95": fmt(target_platform["NGS"]["upper"]),
                "tgs_alt": target_platform["TGS"]["alt"], "tgs_depth": target_platform["TGS"]["depth"],
                "tgs_vaf": fmt(target_platform["TGS"]["vaf"]),
                "tgs_lower95": fmt(target_platform["TGS"]["lower"]), "tgs_upper95": fmt(target_platform["TGS"]["upper"]),
                "ngs_tgs_vaf_delta": fmt(abs(target_platform["NGS"]["vaf"] - target_platform["TGS"]["vaf"])),
                "ngs_reference_vaf_range": fmt(ngs_arm_range),
                "tgs_reference_vaf_range": fmt(tgs_arm_range),
                "reference_arm_vafs": arm_vaf_text,
                "reference_arm_status": reference_arm_status,
                "reference_arm_evidence": reference_arm_evidence,
                "reference_arm_discordance": reference_arm_discordance,
                "target_ngs_state": target_platform_states["NGS"],
                "target_tgs_state": target_platform_states["TGS"],
                "cotwin_alt": twin_pool["alt"], "cotwin_depth": twin_pool["depth"],
                "cotwin_vaf": fmt(twin_pool["vaf"]), "cotwin_lower99": fmt(twin_pool["lower"]),
                "cotwin_upper99": fmt(twin_pool["upper"]),
                "cotwin_ngs_alt": twin_platform["NGS"]["alt"],
                "cotwin_ngs_depth": twin_platform["NGS"]["depth"],
                "cotwin_ngs_vaf": fmt(twin_platform["NGS"]["vaf"]),
                "cotwin_ngs_state": twin_platform_states["NGS"],
                "cotwin_tgs_alt": twin_platform["TGS"]["alt"],
                "cotwin_tgs_depth": twin_platform["TGS"]["depth"],
                "cotwin_tgs_vaf": fmt(twin_platform["TGS"]["vaf"]),
                "cotwin_tgs_state": twin_platform_states["TGS"],
                "cotwin_platform_status": twin_status,
                "LCL7_alt": parent_pool[parents[0]]["alt"], "LCL7_depth": parent_pool[parents[0]]["depth"],
                "LCL7_upper99": fmt(parent_pool[parents[0]]["upper"]),
                "LCL7_ngs_state": parent_platform_states[parents[0]]["NGS"],
                "LCL7_tgs_state": parent_platform_states[parents[0]]["TGS"],
                "LCL7_platform_status": parent_status[parents[0]],
                "LCL8_alt": parent_pool[parents[1]]["alt"], "LCL8_depth": parent_pool[parents[1]]["depth"],
                "LCL8_upper99": fmt(parent_pool[parents[1]]["upper"]),
                "LCL8_ngs_state": parent_platform_states[parents[1]]["NGS"],
                "LCL8_tgs_state": parent_platform_states[parents[1]]["TGS"],
                "LCL8_platform_status": parent_status[parents[1]],
                "called_platforms": ",".join(called_platforms), "called_reference_arms": ",".join(called_arms),
                "non_primary_read_support_arms": ",".join(non_primary_support),
                "pass_callsets": ",".join(pass_sets), "manual_status": "PENDING",
                "manual_bed_action": "", "manual_reason": "",
            }
            row["review_tier"], row["review_priority"] = review_metadata(classification, endpoint)
            output_rows.append(row)

    fields = list(output_rows[0].keys()) if output_rows else []
    write_tsv(args.output, output_rows, fields)
    review = [x for x in output_rows if x["review_tier"] != "NOT_ACTIONABLE"]
    write_tsv(args.manual_sheet, review, fields)
    counts: dict[str, int] = defaultdict(int)
    for row in output_rows:
        counts[f"{row['target']}:{row['endpoint']}:{row['classification']}"] += 1
    for key in sorted(counts):
        print(key, counts[key])


if __name__ == "__main__":
    main()
