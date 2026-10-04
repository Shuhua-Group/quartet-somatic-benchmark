#!/usr/bin/env python3
import argparse
import csv
import pathlib
import re
from collections import Counter

p = argparse.ArgumentParser()
p.add_argument("--tracks", required=True)
p.add_argument("--review-template", required=True)
p.add_argument("--out", required=True)
p.add_argument("--fasta", required=True)
p.add_argument("--window", type=int, default=75)
p.add_argument("--batch-size", type=int, default=50)
p.add_argument("--max-panel-height", type=int, default=1100)
p.add_argument("--expected-loci", type=int, required=True)
a = p.parse_args(); out = pathlib.Path(a.out); out.mkdir(parents=True, exist_ok=True)
internal = out / "internal"
internal.mkdir(parents=True, exist_ok=True)
tracks = list(csv.DictReader(open(a.tracks), delimiter="\t"))
rows = list(csv.DictReader(open(a.review_template), delimiter="\t"))
required = {"variant_id", "chrom", "pos", "ref", "alt", "truth_tier", "primary_family_state", "negative_confidence_subclass", "review_queue", "review_priority"}
missing = sorted(required - set(rows[0] if rows else []))
if missing:
    raise SystemExit("missing review-template fields: " + ",".join(missing))
if len(rows) != a.expected_loci:
    raise SystemExit(f"review loci={len(rows)}, expected={a.expected_loci}")
if len({r["variant_id"] for r in rows}) != len(rows):
    raise SystemExit("duplicate variant_id in review template")
queue_order = ["PRIMARY_REFERENCE_ROBUST", "LINEAR_SPECIFIC", "PANGENOME_RESCUED", "FAMILY_RESOLUTION"]
if set(r["review_queue"] for r in rows) != set(queue_order):
    raise SystemExit("review queue contract mismatch")
chrom_order = {f"chr{i}": i for i in range(1, 23)}; chrom_order.update({"chrX": 23, "chrY": 24, "chrM": 25})
sample_order = {"LCL5": 0, "LCL6": 1, "LCL7": 2, "LCL8": 3}
lane_order = {"linear_GRCh38": 0, "graph_CPC1_HPRC1": 1}
platform_order = {"NGS": 0, "HiFi": 1}
# Reviewer-facing ordering and identifiers are deliberately independent of evidence
# class. Queue/tier labels are retained only in the internal provenance key.
rows.sort(key=lambda r: (chrom_order.get(r["chrom"], 99), int(r["pos"]), r["ref"], r["alt"]))
review_fields = ["variant_id", "chrom", "pos", "ref", "alt", "batch_id", "snapshot_file",
                 "decision", "reason", "reviewer_code", "review_date", "rules_version"]
provenance_fields = list(rows[0]) + ["batch_id", "snapshot_file"]
summary = []
with open(out / "LCL5.IGV.review_master.tsv", "w", newline="") as master, \
     open(internal / "LCL5.IGV.provenance_key.tsv", "w", newline="") as key_handle:
    writer = csv.DictWriter(master, delimiter="\t", fieldnames=review_fields, lineterminator="\n")
    key_writer = csv.DictWriter(key_handle, delimiter="\t", fieldnames=provenance_fields, lineterminator="\n")
    writer.writeheader(); key_writer.writeheader()
    for chrom in sorted({r["chrom"] for r in rows}, key=lambda x: chrom_order.get(x, 99)):
        cr = [r for r in rows if r["chrom"] == chrom]
        for start in range(0, len(cr), a.batch_size):
            chunk = cr[start:start+a.batch_size]; batch = f"BLINDED.{chrom}.part{start//a.batch_size+1:02d}"
            bdir = out / "batches" / chrom; sdir = out / "snapshots" / chrom / batch
            bdir.mkdir(parents=True, exist_ok=True); sdir.mkdir(parents=True, exist_ok=True)
            batch_file = bdir / f"{batch}.igv.batch.txt"
            chrom_tracks = [t for t in tracks if t["chrom"] in {"ALL", chrom}]
            chrom_tracks.sort(key=lambda t: (sample_order[t["sample"]], lane_order[t["reference_lane"]], platform_order[t["platform"]]))
            if len(chrom_tracks) != 16:
                raise SystemExit(f"{chrom} has {len(chrom_tracks)} tracks, expected 16")
            with open(batch_file, "w") as h:
                h.write("new\n"); h.write(f"genome {a.fasta}\n")
                for t in chrom_tracks: h.write(f"load {t['bam']}\n")
                h.write("setSleepInterval 500\n"); h.write(f"maxPanelHeight {a.max_panel_height}\n"); h.write(f"snapshotDirectory {sdir}\n")
                for r in chunk:
                    pos = int(r["pos"]); safe = re.sub(r"[^A-Za-z0-9_.-]", "_", r["variant_id"]); png = safe + ".png"
                    h.write(f"goto {chrom}:{max(1,pos-a.window)}-{pos+a.window}\n"); h.write(f"sort base {pos}\n"); h.write(f"snapshot {png}\n")
                    public = {field: "" for field in review_fields}
                    public.update({field: r[field] for field in ("variant_id", "chrom", "pos", "ref", "alt")})
                    public.update(batch_id=batch, snapshot_file=str(sdir/png))
                    writer.writerow(public)
                    private = dict(r); private.update(batch_id=batch, snapshot_file=str(sdir/png))
                    key_writer.writerow(private)
                h.write("exit\n")
            summary.append([batch, chrom, len(chunk), len(chrom_tracks), str(batch_file), str(sdir)])
with open(out / "batch_manifest.tsv", "w", newline="") as h:
    w = csv.writer(h, delimiter="\t", lineterminator="\n"); w.writerow(["batch_id", "chrom", "n_loci", "n_tracks", "batch_file", "snapshot_directory"]); w.writerows(summary)
with open(internal / "queue_counts.tsv", "w", newline="") as h:
    w = csv.writer(h, delimiter="\t", lineterminator="\n"); w.writerow(["review_queue", "n_loci"]); counts = Counter(r["review_queue"] for r in rows)
    for queue in queue_order: w.writerow([queue, counts[queue]])
with open(internal / "tier_counts.tsv", "w", newline="") as h:
    w = csv.writer(h, delimiter="\t", lineterminator="\n"); w.writerow(["truth_tier", "n_loci"])
    for tier, n in sorted(Counter(r["truth_tier"] for r in rows).items()): w.writerow([tier, n])
print(f"PASS\tloci={len(rows)}\tbatches={len(summary)}\ttracks_per_batch=16")
