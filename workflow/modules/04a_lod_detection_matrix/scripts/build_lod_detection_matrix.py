#!/usr/bin/env python3
import argparse
import gzip
import os
import subprocess
import sys
from collections import Counter, defaultdict
from pathlib import Path

from common import as_float, as_int, open_text, read_tsv, require_fields, sha256, write_input_manifest, write_tsv


REGISTERED_CHROMS = [f"chr{i}" for i in range(1, 23)] + ["chrX"]


def parse_kv(path):
    result = {}
    with open(path, encoding="utf-8") as handle:
        for line in handle:
            if not line.strip() or line.startswith("#"):
                continue
            if "=" not in line:
                raise SystemExit(f"invalid key=value line in {path}: {line.rstrip()}")
            key, value = line.rstrip("\n").split("=", 1)
            if key in result:
                raise SystemExit(f"duplicate key in {path}: {key}")
            result[key] = value
    return result


def parse_metric_tsv(path):
    fields, rows = read_tsv(path)
    require_fields(fields, ["metric", "value"], str(path))
    result = {}
    for row in rows:
        if row["metric"] in result:
            raise SystemExit(f"duplicate metric in {path}: {row['metric']}")
        result[row["metric"]] = row["value"]
    return result


def parse_achieved_depth(path):
    fields, rows = read_tsv(path)
    require_fields(fields, ["positions", "mean_depth"], str(path))
    if len(rows) != 1:
        raise SystemExit(f"achieved-depth table must contain one row: {path}")
    positions = as_int(rows[0]["positions"], f"positions in {path}")
    mean_depth = as_float(rows[0]["mean_depth"])
    if positions <= 0 or mean_depth < 0:
        raise SystemExit(f"invalid achieved-depth values: {path}")
    return positions, mean_depth


def verify_recorded_hashes(manifest_path, required_paths):
    recorded = {}
    manifest_dir = os.path.dirname(os.path.realpath(manifest_path))
    with open(manifest_path, encoding="utf-8") as handle:
        for line in handle:
            if not line.strip():
                continue
            fields = line.rstrip("\n").split(None, 1)
            if len(fields) != 2:
                raise SystemExit(f"invalid sha256 line in {manifest_path}: {line.rstrip()}")
            digest, path = fields
            resolved = path if os.path.isabs(path) else os.path.join(manifest_dir, path)
            recorded[os.path.realpath(resolved)] = digest
    for path in required_paths:
        real = os.path.realpath(path)
        if real not in recorded:
            raise SystemExit(f"outputs.sha256 does not record required file: {path}")
        actual = sha256(path)
        if actual != recorded[real]:
            raise SystemExit(f"recorded SHA256 mismatch: {path}")


def split_number_list(value):
    if value in (None, "", "."):
        return []
    return value.split(",")


def select_alt_value(value, alt_index, number_of_alts):
    values = split_number_list(value)
    if not values:
        return "NA"
    if number_of_alts == 1 and len(values) == 1:
        return values[0]
    return values[alt_index] if len(values) == number_of_alts and alt_index < len(values) else "NA"


def parse_vcf(vcf_path, expected_samples, task_chrom, target_lookup):
    direct_samples = None
    exact = {}
    with open_text(vcf_path) as handle:
        for line_number, line in enumerate(handle, 1):
            if line.startswith("##"):
                continue
            if line.startswith("#CHROM"):
                header = line.rstrip("\n").split("\t")
                direct_samples = header[9:]
                if direct_samples != expected_samples:
                    raise SystemExit(
                        f"VCF sample contract failed: {vcf_path} expected={','.join(expected_samples)} observed={','.join(direct_samples)}"
                    )
                continue
            if line.startswith("#"):
                continue
            if direct_samples is None:
                raise SystemExit(f"VCF lacks #CHROM header before records: {vcf_path}")
            fields = line.rstrip("\n").split("\t")
            if len(fields) < 10:
                raise SystemExit(f"invalid VCF record line {line_number}: {vcf_path}")
            chrom, pos_text, _identifier, ref, alt_text, _qual, filter_value, _info, format_text = fields[:9]
            if chrom != task_chrom:
                raise SystemExit(f"record outside task chromosome in {vcf_path}: {chrom} expected={task_chrom}")
            pos = as_int(pos_text, f"VCF POS line {line_number}")
            alts = alt_text.split(",")
            format_keys = format_text.split(":")
            sample_values = fields[9 + direct_samples.index("LCL5")].split(":")
            fmt = dict(zip(format_keys, sample_values))
            ad_values = split_number_list(fmt.get("AD", "."))
            for alt_index, alt in enumerate(alts):
                key = (chrom, pos, ref, alt)
                if key not in target_lookup:
                    continue
                if key in exact:
                    raise SystemExit(f"duplicate exact allele in VCF {vcf_path}: {chrom}:{pos}:{ref}:{alt}")
                ref_count = ad_values[0] if ad_values and ad_values[0] != "." else "NA"
                alt_count = ad_values[alt_index + 1] if len(ad_values) > alt_index + 1 and ad_values[alt_index + 1] != "." else "NA"
                ref_number = as_float(ref_count)
                alt_number = as_float(alt_count)
                allele_depth = ref_number + alt_number if ref_number == ref_number and alt_number == alt_number else float("nan")
                ad_vaf = alt_number / allele_depth if allele_depth == allele_depth and allele_depth > 0 else float("nan")
                reported = fmt.get("AF", fmt.get("VAF", "."))
                exact[key] = {
                    "exact_record_present": 1,
                    "exact_pass_detected": int(filter_value == "PASS"),
                    "call_state": "PASS_EXACT_ALLELE" if filter_value == "PASS" else "FILTERED_EXACT_ALLELE",
                    "filter": filter_value,
                    "genotype": fmt.get("GT", "NA") if fmt.get("GT", ".") != "." else "NA",
                    "ref_count": ref_count,
                    "alt_count": alt_count,
                    "allelic_depth": f"{allele_depth:.12g}" if allele_depth == allele_depth else "NA",
                    "format_dp": fmt.get("DP", "NA") if fmt.get("DP", ".") != "." else "NA",
                    "ad_vaf": f"{ad_vaf:.12g}" if ad_vaf == ad_vaf else "NA",
                    "reported_vaf": select_alt_value(reported, alt_index, len(alts)),
                }
    if direct_samples is None:
        raise SystemExit(f"VCF lacks #CHROM header: {vcf_path}")
    return direct_samples, exact


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--sites", required=True)
    parser.add_argument("--tasks", required=True)
    parser.add_argument("--query-root", required=True)
    parser.add_argument("--bcftools", default="bcftools")
    parser.add_argument("--skip-index-validation", action="store_true")
    parser.add_argument("--expected-sites", type=int, required=True)
    parser.add_argument("--expected-tasks", type=int, required=True)
    parser.add_argument("--expected-design-cells", type=int, required=True)
    parser.add_argument("--expected-matrix-rows", type=int, required=True)
    parser.add_argument("--outdir", required=True)
    args = parser.parse_args()
    outdir = Path(args.outdir)
    outdir.mkdir(parents=True, exist_ok=True)

    site_fields, sites = read_tsv(args.sites)
    task_fields, tasks = read_tsv(args.tasks)
    if site_fields != ["variant_id", "chrom", "pos", "ref", "alt"]:
        raise SystemExit(f"unexpected sites header: {site_fields}")
    if task_fields != ["task_id", "platform", "target_depth", "seed", "chrom"]:
        raise SystemExit(f"unexpected tasks header: {task_fields}")
    if len(sites) != args.expected_sites or len(tasks) != args.expected_tasks:
        raise SystemExit(f"input count contract failed: sites={len(sites)}/{args.expected_sites} tasks={len(tasks)}/{args.expected_tasks}")

    site_ids = set()
    sites_by_chrom = defaultdict(list)
    for row in sites:
        pos = as_int(row["pos"], f"site POS {row['variant_id']}")
        expected_id = f"{row['chrom']}:{pos}:{row['ref']}:{row['alt']}"
        if row["variant_id"] != expected_id:
            raise SystemExit(f"variant identity mismatch: {row['variant_id']} versus {expected_id}")
        if row["variant_id"] in site_ids:
            raise SystemExit(f"duplicate site: {row['variant_id']}")
        if len(row["ref"]) != 1 or len(row["alt"]) != 1 or row["ref"] == row["alt"]:
            raise SystemExit(f"LOD registry is not biallelic SNV: {row['variant_id']}")
        site_ids.add(row["variant_id"])
        converted = dict(row)
        converted["pos"] = pos
        sites_by_chrom[row["chrom"]].append(converted)

    task_ids = []
    combinations = set()
    cells = defaultdict(set)
    for row in tasks:
        task_id = as_int(row["task_id"], "task_id")
        seed = as_int(row["seed"], f"seed task {task_id}")
        if row["platform"] not in {"NGS", "HIFI"}:
            raise SystemExit(f"unexpected platform task {task_id}: {row['platform']}")
        combination = (row["platform"], row["target_depth"], seed, row["chrom"])
        if combination in combinations:
            raise SystemExit(f"duplicate task combination: {combination}")
        combinations.add(combination)
        task_ids.append(task_id)
        cells[(row["platform"], row["target_depth"], seed)].add(row["chrom"])
        row["task_id"] = task_id
        row["seed"] = seed
    if sorted(task_ids) != list(range(1, len(tasks) + 1)):
        raise SystemExit("task IDs are not sequential from 1")
    if len(cells) != args.expected_design_cells:
        raise SystemExit(f"design-cell count failed: {len(cells)}/{args.expected_design_cells}")
    task_chroms = set(next(iter(cells.values())))
    for cell, chroms in cells.items():
        if chroms != task_chroms:
            raise SystemExit(f"design cell lacks a complete chromosome set: {cell}")
    if set(sites_by_chrom) - task_chroms:
        raise SystemExit(f"site chromosomes absent from task manifest: {sorted(set(sites_by_chrom)-task_chroms)}")
    if args.expected_tasks == 391 and task_chroms != set(REGISTERED_CHROMS):
        raise SystemExit("production task chromosome contract is not chr1-22,X")

    matrix = []
    task_summary = []
    manifest_specs = [("lod_sites", args.sites), ("lod_tasks", args.tasks)]
    expected_rows_from_mapping = 0
    for task in sorted(tasks, key=lambda x: x["task_id"]):
        task_id = task["task_id"]
        platform = task["platform"]
        target_depth = task["target_depth"]
        seed = task["seed"]
        chrom = task["chrom"]
        task_dir = Path(args.query_root) / platform / f"{target_depth}x" / f"seed{seed}" / chrom
        required = {
            "vcf": task_dir / "query.vcf.gz",
            "index": task_dir / "query.vcf.gz.tbi",
            "contract": task_dir / "task_contract.txt",
            "depth": task_dir / "achieved_depth.tsv",
            "confinement": task_dir / "region_confinement.tsv",
            "samples": task_dir / "vcf.samples.txt",
            "sha": task_dir / "outputs.sha256",
            "completed": task_dir / "completed.txt",
        }
        for label, path in required.items():
            if not path.is_file() or path.stat().st_size == 0:
                raise SystemExit(f"task {task_id} missing {label}: {path}")
        contract = parse_kv(required["contract"])
        expected_contract = {
            "task_id": str(task_id), "platform": platform, "target_depth": target_depth,
            "seed": str(seed), "chrom": chrom,
        }
        for key, expected in expected_contract.items():
            if contract.get(key) != expected:
                raise SystemExit(f"task contract mismatch task={task_id} key={key} expected={expected} observed={contract.get(key)}")
        expected_samples = ["LCL5", "Parents"] if platform == "NGS" else ["LCL5"]
        stored_samples = [line.strip() for line in required["samples"].read_text(encoding="utf-8").splitlines() if line.strip()]
        if stored_samples != expected_samples:
            raise SystemExit(f"stored sample contract failed task={task_id}: expected={expected_samples} observed={stored_samples}")
        confinement = parse_metric_tsv(required["confinement"])
        if confinement.get("region_outside_calls") != "0":
            raise SystemExit(f"region confinement failed task={task_id}: {confinement}")
        depth_positions, mean_depth = parse_achieved_depth(required["depth"])
        verify_recorded_hashes(required["sha"], [required["vcf"], required["index"]])
        if not args.skip_index_validation:
            check = subprocess.run([args.bcftools, "index", "-n", str(required["vcf"])], text=True, capture_output=True)
            if check.returncode != 0:
                raise SystemExit(f"invalid VCF index task={task_id}: {check.stderr.strip()}")
        chrom_sites = sites_by_chrom.get(chrom, [])
        lookup = {(x["chrom"], x["pos"], x["ref"], x["alt"]): x for x in chrom_sites}
        direct_samples, exact = parse_vcf(required["vcf"], expected_samples, chrom, lookup)
        expected_rows_from_mapping += len(chrom_sites)
        cell = f"{platform}|{target_depth}|seed{seed}"
        state_counts = Counter()
        for site in chrom_sites:
            key = (site["chrom"], site["pos"], site["ref"], site["alt"])
            call = exact.get(key, {
                "exact_record_present": 0, "exact_pass_detected": 0, "call_state": "NOT_RECORDED",
                "filter": "NA", "genotype": "NA", "ref_count": "NA", "alt_count": "NA",
                "allelic_depth": "NA", "format_dp": "NA", "ad_vaf": "NA", "reported_vaf": "NA",
            })
            state_counts[call["call_state"]] += 1
            matrix.append({
                "task_id": task_id, "design_cell": cell, "platform": platform, "target_depth": target_depth,
                "seed": seed, "chrom": chrom, "variant_id": site["variant_id"], "pos": site["pos"],
                "ref": site["ref"], "alt": site["alt"], "vcf_samples": ",".join(direct_samples),
                "achieved_depth_positions": depth_positions, "achieved_mean_depth": f"{mean_depth:.12g}", **call,
            })
        task_summary.append({
            "task_id": task_id, "design_cell": cell, "platform": platform, "target_depth": target_depth,
            "seed": seed, "chrom": chrom, "target_loci": len(chrom_sites),
            "pass_exact": state_counts["PASS_EXACT_ALLELE"],
            "filtered_exact": state_counts["FILTERED_EXACT_ALLELE"],
            "not_recorded": state_counts["NOT_RECORDED"],
            "vcf_records": subprocess.run([args.bcftools, "index", "-n", str(required["vcf"])], text=True, capture_output=True).stdout.strip() if not args.skip_index_validation else "NOT_CHECKED_IN_TEST",
            "achieved_mean_depth": f"{mean_depth:.12g}",
        })
        manifest_specs.extend([
            (f"task_{task_id}_query_vcf", required["vcf"]),
            (f"task_{task_id}_query_vcf_index", required["index"]),
            (f"task_{task_id}_contract", required["contract"]),
            (f"task_{task_id}_outputs_sha256", required["sha"]),
        ])

    if expected_rows_from_mapping != args.expected_matrix_rows or len(matrix) != args.expected_matrix_rows:
        raise SystemExit(f"matrix row contract failed: mapped={expected_rows_from_mapping} rows={len(matrix)} expected={args.expected_matrix_rows}")
    per_site = Counter(row["variant_id"] for row in matrix)
    bad_site_replication = {variant: count for variant, count in per_site.items() if count != args.expected_design_cells}
    if bad_site_replication:
        raise SystemExit(f"site-to-design-cell mapping failed for {len(bad_site_replication)} loci")

    matrix_fields = [
        "task_id", "design_cell", "platform", "target_depth", "seed", "chrom", "variant_id", "pos", "ref", "alt",
        "vcf_samples", "achieved_depth_positions", "achieved_mean_depth", "exact_record_present", "exact_pass_detected",
        "call_state", "filter", "genotype", "ref_count", "alt_count", "allelic_depth", "format_dp", "ad_vaf", "reported_vaf",
    ]
    write_tsv(outdir / "lod_exact_allele_detection_matrix.tsv.gz", matrix_fields, matrix)
    write_tsv(outdir / "lod_task_summary.tsv", list(task_summary[0]), task_summary)
    design_summary = []
    for cell in sorted(cells):
        platform, target_depth, seed = cell
        rows = [row for row in matrix if row["platform"] == platform and row["target_depth"] == target_depth and row["seed"] == seed]
        counts = Counter(row["call_state"] for row in rows)
        design_summary.append({
            "platform": platform, "target_depth": target_depth, "seed": seed, "registered_loci": len(rows),
            "pass_exact": counts["PASS_EXACT_ALLELE"], "filtered_exact": counts["FILTERED_EXACT_ALLELE"],
            "not_recorded": counts["NOT_RECORDED"],
            "pass_fraction_of_registered_candidates": f"{counts['PASS_EXACT_ALLELE']/len(rows):.12g}",
            "interpretation": "UNLABELED_CANDIDATE_DETECTION_FRACTION_NOT_SENSITIVITY",
        })
    write_tsv(outdir / "lod_design_cell_summary.tsv", list(design_summary[0]), design_summary)
    write_tsv(outdir / "lod_matrix_contract.tsv", ["metric", "value"], [
        {"metric": "registered_loci", "value": len(sites)},
        {"metric": "chromosome_tasks", "value": len(tasks)},
        {"metric": "design_cells", "value": len(cells)},
        {"metric": "matrix_rows", "value": len(matrix)},
        {"metric": "rows_per_locus", "value": args.expected_design_cells},
        {"metric": "primary_detection", "value": "EXACT_CHROM_POS_REF_ALT_AND_FILTER_PASS"},
        {"metric": "truth_or_igv_labels_consumed", "value": 0},
        {"metric": "analysis_status", "value": "UNLABELED_DETECTION_MATRIX_NOT_LOD_INFERENCE"},
        {"metric": "gate", "value": "PASS"},
    ])
    write_input_manifest(outdir / "input_manifest.tsv", manifest_specs)
    versions = None if args.skip_index_validation else subprocess.run([args.bcftools, "--version"], text=True, capture_output=True)
    (outdir / "software_versions.txt").write_text(
        f"python={sys.version.replace(chr(10), ' ')}\nbcftools={versions.stdout.splitlines()[0] if versions is not None and versions.returncode == 0 and versions.stdout else 'SKIPPED_SYNTHETIC_TEST' if versions is None else args.bcftools}\n",
        encoding="utf-8",
    )
    print(f"LOD_MATRIX_GATE=PASS sites={len(sites)} tasks={len(tasks)} design_cells={len(cells)} rows={len(matrix)} labels_consumed=0")


if __name__ == "__main__":
    main()
