#!/usr/bin/env python3
from __future__ import annotations

import argparse
import glob
import os
from collections import defaultdict
from pathlib import Path

import pysam

from common import (allele_type, contig_from_filename, contig_in_scope, is_primary_seed,
                    load_config, read_tsv, run, variant_key,
                    variant_type_in_scope, write_tsv)


def normalize_dataset(row: dict[str, str], fasta: str, outdir: Path, log: Path) -> Path | None:
    paths = sorted(glob.glob(os.path.expandvars(row["vcf_glob"])))
    if not paths:
        return None
    # Shell lexical order is chr1,chr10,...,chr2 and can violate bcftools
    # concat's expected sequence order.  Order chromosome shards by the exact
    # FASTA dictionary used for normalization.
    if len(paths) > 1:
        with pysam.FastaFile(fasta) as reference:
            contig_rank = {contig: i for i, contig in enumerate(reference.references)}
        paths = sorted(
            paths,
            key=lambda path: (
                contig_rank.get(contig_from_filename(path) or "", len(contig_rank)),
                path,
            ),
        )
    out = outdir / f"{row['dataset_id']}.norm.vcf.gz"
    tmp = outdir / f"{row['dataset_id']}.unsorted.bcf"
    sort_tmp = outdir / "tmp"
    sort_tmp.mkdir(parents=True, exist_ok=True)
    if len(paths) == 1:
        source = ["bcftools", "view", "-Ou", paths[0]]
    else:
        source = ["bcftools", "concat", "-a", "-D", "-Ou", *paths]
    command = " ".join(map(shell_quote, source))
    command += " | " + " ".join(map(shell_quote, ["bcftools", "norm", "-m", "-any", "-f", fasta, "-c", "e", "-Ob", "-o", str(tmp)]))
    result = run(["bash", "-o", "pipefail", "-c", command], log=log, check=False)
    if result.returncode:
        raise RuntimeError(f"normalization failed for {row['dataset_id']}; likely coordinate/REF mismatch; see {log}")
    run(["bcftools", "sort", "-T", str(sort_tmp), "-Oz", "-o", str(out), str(tmp)], log=log)
    run(["tabix", "-f", "-p", "vcf", str(out)], log=log)
    tmp.unlink(missing_ok=True)
    return out


def shell_quote(value: str) -> str:
    import shlex
    return shlex.quote(value)


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--config", required=True)
    parser.add_argument("--manifest", required=True)
    parser.add_argument("--coordinate", default="GRCh38")
    parser.add_argument("--outdir", required=True)
    args = parser.parse_args()

    config = load_config(args.config)
    fasta = config["references"][args.coordinate]["fasta"]
    outdir = Path(args.outdir)
    normdir = outdir / "normalized_vcfs"
    logdir = outdir / "logs"
    sort_tmp = outdir / "tmp"
    normdir.mkdir(parents=True, exist_ok=True)
    sort_tmp.mkdir(parents=True, exist_ok=True)
    rows = [x for x in read_tsv(args.manifest) if x["reference_space"] == args.coordinate]

    variants: dict[str, dict] = {}
    provenance: list[dict[str, str]] = []
    for row in rows:
        normalized = normalize_dataset(row, fasta, normdir, logdir / "normalization.log")
        if normalized is None:
            continue
        with pysam.VariantFile(str(normalized)) as vcf:
            for rec in vcf:
                for alt in rec.alts or []:
                    key = variant_key(rec.chrom, rec.pos, rec.ref, alt)
                    filters = ";".join(rec.filter.keys()) or "."
                    # VCF '.' means filters were not applied, not that the record
                    # passed. Only an explicit PASS can seed a candidate.
                    is_pass = filters == "PASS"
                    if key not in variants:
                        variants[key] = {
                            "chrom": rec.chrom, "pos": rec.pos, "ref": rec.ref, "alt": alt,
                            "type": allele_type(rec.ref, alt), "datasets": set(), "targets": set(),
                            "platforms": set(), "reference_arms": set(), "call_modes": set(),
                            "roles": set(), "pass_datasets": set(),
                        }
                    item = variants[key]
                    item["datasets"].add(row["dataset_id"])
                    item["targets"].add(row["target_sample"])
                    item["platforms"].add(row["platform"])
                    item["reference_arms"].add(row["reference_arm"])
                    item["call_modes"].add(row["call_mode"])
                    item["roles"].add(row["role"])
                    if is_pass:
                        item["pass_datasets"].add(row["dataset_id"])
                    call = {
                        "variant_id": key, "chrom": rec.chrom, "pos": str(rec.pos),
                        "ref": rec.ref, "alt": alt, "type": item["type"],
                        "dataset_id": row["dataset_id"], "target_sample": row["target_sample"],
                        "platform": row["platform"], "reference_space": row["reference_space"],
                        "reference_arm": row["reference_arm"], "call_mode": row["call_mode"],
                        "caller": row["caller"], "role": row["role"], "filter": filters,
                        "pass": "1" if is_pass else "0", "qual": "." if rec.qual is None else f"{rec.qual:g}",
                    }
                    provenance.append(call)

    calls_by_variant: dict[str, list[dict[str, str]]] = defaultdict(list)
    for call in provenance:
        calls_by_variant[call["variant_id"]].append(call)

    seed_reason: dict[str, str] = {}
    included_keys: set[str] = set()
    out_of_scope_allele_keys = {
        key for key, item in variants.items()
        if not variant_type_in_scope(item["type"], config)
    }
    out_of_scope_contig_keys = {
        key for key, item in variants.items()
        if not contig_in_scope(item["chrom"], config)
    }
    out_of_scope_keys = out_of_scope_allele_keys | out_of_scope_contig_keys
    for key, calls in calls_by_variant.items():
        if key in out_of_scope_keys:
            continue
        seeds = [call for call in calls if is_primary_seed(call)]
        if seeds:
            included_keys.add(key)
            seed_reason[key] = ",".join(sorted({
                f"{call['platform']}:{call['dataset_id']}:{call['filter']}" for call in seeds
            }))

    # Non-seeding calls remain in the audit output but cannot create candidates.
    candidate_provenance = [x for x in provenance if x["variant_id"] in included_keys]
    out_of_scope_provenance = [x for x in provenance if x["variant_id"] in out_of_scope_keys]
    rejected_provenance = [
        x for x in provenance
        if x["variant_id"] not in included_keys and x["variant_id"] not in out_of_scope_keys
    ]

    contigs = []
    with pysam.FastaFile(fasta) as ref:
        contigs = list(zip(ref.references, ref.lengths))
    header = pysam.VariantHeader()
    header.add_meta("fileformat", value="VCFv4.2")
    header.add_meta("reference", value=fasta)
    header.add_line('##INFO=<ID=TYPE,Number=1,Type=String,Description="Normalized allele type">')
    header.add_line('##INFO=<ID=DATASETS,Number=.,Type=String,Description="Contributing callsets">')
    header.add_line('##INFO=<ID=TARGETS,Number=.,Type=String,Description="Samples in which the allele was called">')
    header.add_line('##INFO=<ID=PLATFORMS,Number=.,Type=String,Description="Contributing platforms; reference arms are not independent">')
    header.add_line('##INFO=<ID=REFARMS,Number=.,Type=String,Description="Contributing reference arms">')
    header.add_line('##INFO=<ID=PASSSETS,Number=.,Type=String,Description="Contributing PASS callsets">')
    header.add_line('##INFO=<ID=SEEDREASON,Number=.,Type=String,Description="PASS discovery callsets that admitted the allele">')
    for contig, length in contigs:
        header.contigs.add(contig, length=length)
    unsorted = outdir / "candidate_union.unsorted.vcf.gz"
    with pysam.VariantFile(str(unsorted), "wz", header=header) as outvcf:
        for key in included_keys:
            item = variants[key]
            rec = outvcf.new_record(contig=item["chrom"], start=item["pos"] - 1,
                                    stop=item["pos"] - 1 + len(item["ref"]),
                                    alleles=(item["ref"], item["alt"]))
            rec.info["TYPE"] = item["type"]
            rec.info["DATASETS"] = tuple(sorted(item["datasets"]))
            rec.info["TARGETS"] = tuple(sorted(item["targets"]))
            rec.info["PLATFORMS"] = tuple(sorted(item["platforms"]))
            rec.info["REFARMS"] = tuple(sorted(item["reference_arms"]))
            if item["pass_datasets"]:
                rec.info["PASSSETS"] = tuple(sorted(item["pass_datasets"]))
            rec.info["SEEDREASON"] = tuple(seed_reason[key].split(","))
            outvcf.write(rec)
    final_vcf = outdir / "candidate_union.vcf.gz"
    run(["bcftools", "sort", "-T", str(sort_tmp), "-Oz", "-o", str(final_vcf), str(unsorted)],
        log=logdir / "candidate_sort.log")
    run(["tabix", "-f", "-p", "vcf", str(final_vcf)], log=logdir / "candidate_sort.log")
    unsorted.unlink(missing_ok=True)

    prov_fields = ["variant_id", "chrom", "pos", "ref", "alt", "type", "dataset_id",
                   "target_sample", "platform", "reference_space", "reference_arm", "call_mode",
                   "caller", "role", "filter", "pass", "qual"]
    write_tsv(outdir / "candidate_provenance.tsv.gz", candidate_provenance, prov_fields)
    write_tsv(outdir / "filtered_rescue_only.provenance.tsv.gz", rejected_provenance, prov_fields)
    write_tsv(outdir / "out_of_scope.provenance.tsv.gz", out_of_scope_provenance, prov_fields)

    audit_rows = []
    for key, item in variants.items():
        calls = calls_by_variant[key]
        audit_rows.append({
            "variant_id": key,
            "chrom": item["chrom"],
            "pos": str(item["pos"]),
            "ref": item["ref"],
            "alt": item["alt"],
            "status": (
                "OUT_OF_SCOPE_CONTIG" if key in out_of_scope_contig_keys else
                "OUT_OF_SCOPE_ALLELE" if key in out_of_scope_allele_keys else
                "PRIMARY_CANDIDATE" if key in included_keys else
                "RESCUE_AUDIT_ONLY"
            ),
            "reason": (
                f"{item['chrom']} is outside configured nuclear benchmark contigs"
                if key in out_of_scope_contig_keys else
                f"{item['type']} is outside configured benchmark scope"
                if key in out_of_scope_allele_keys else
                seed_reason.get(key, "no qualifying PASS discovery call")
            ),
            "datasets": ",".join(sorted(item["datasets"])),
            "pass_datasets": ",".join(sorted(item["pass_datasets"])),
            "n_calls": str(len(calls)),
        })
    audit_fields = ["variant_id", "chrom", "pos", "ref", "alt", "status", "reason",
                    "datasets", "pass_datasets", "n_calls"]
    write_tsv(outdir / "candidate_admission_audit.tsv.gz", audit_rows, audit_fields)
    print(
        f"{args.coordinate}: {len(included_keys)} primary candidates; "
        f"{len(out_of_scope_keys)} out-of-scope alleles; "
        f"{len(variants) - len(included_keys) - len(out_of_scope_keys)} rescue/audit-only alleles; "
        f"{len(rows)} manifest rows"
    )


if __name__ == "__main__":
    main()
