#!/usr/bin/env python3
import argparse
import csv

CHROMS = [f"chr{i}" for i in range(1, 23)] + ["chrX", "chrY", "chrM"]
p = argparse.ArgumentParser()
p.add_argument("--sources", required=True)
p.add_argument("--output", required=True)
a = p.parse_args()
with open(a.sources) as h:
    sources = list(csv.DictReader(h, delimiter="\t"))
required = {"track_id", "platform", "reference_lane", "sample", "chrom_mode", "bam_pattern", "provenance"}
if len(sources) != 16:
    raise SystemExit(f"expected 16 formal track sources, found {len(sources)}")
if set(sources[0]) != required:
    raise SystemExit(f"track source columns differ: {sorted(set(sources[0]) ^ required)}")
keys = {(r["platform"], r["reference_lane"], r["sample"]) for r in sources}
expected = {(p, lane, sample) for p in ("NGS", "HiFi") for lane in ("linear_GRCh38", "graph_CPC1_HPRC1") for sample in ("LCL5", "LCL6", "LCL7", "LCL8")}
if keys != expected:
    raise SystemExit(f"formal track design mismatch: missing={sorted(expected-keys)}, extra={sorted(keys-expected)}")
rows = []
for r in sources:
    if r["chrom_mode"] not in {"ALL", "CHR"}:
        raise SystemExit(f"invalid chrom_mode for {r['track_id']}: {r['chrom_mode']}")
    chroms = ["ALL"] if r["chrom_mode"] == "ALL" else CHROMS
    for chrom in chroms:
        bam = r["bam_pattern"].replace("{CHR}", chrom)
        rows.append([r["track_id"] + ("." + chrom if r["chrom_mode"] == "CHR" else ""), r["platform"], r["reference_lane"], r["sample"], chrom, bam, r["provenance"]])
with open(a.output, "w", newline="") as h:
    w = csv.writer(h, delimiter="\t", lineterminator="\n")
    w.writerow(["track_id", "platform", "reference_lane", "sample", "chrom", "bam", "provenance"])
    w.writerows(rows)
print(f"PASS\ttrack_sources={len(sources)}\tmanifest_rows={len(rows)}")
