#!/usr/bin/env python3
import csv, sys
from pathlib import Path
src, dst = map(Path, sys.argv[1:3])
rows = list(csv.DictReader(src.open(), delimiter="\t"))
need = {"variant_id","chrom","pos","ref","alt","final_igv_disposition","truth_tier","family_state","context","copy_state","interim_partition"}
if len(rows) != 1613 or len({r["variant_id"] for r in rows}) != 1613 or not need <= set(rows[0]):
    raise SystemExit("ERROR frozen 1613-row crosswalk contract failed")
for r in rows:
    expected=f'{r["chrom"]}:{r["pos"]}:{r["ref"]}:{r["alt"]}'
    if r["variant_id"] != expected: raise SystemExit(f"ERROR variant identity mismatch: {r['variant_id']}")
dst.parent.mkdir(parents=True, exist_ok=True)
with dst.open("w", newline="") as h:
    w=csv.DictWriter(h, fieldnames=list(rows[0]), delimiter="\t", lineterminator="\n"); w.writeheader(); w.writerows(rows)
print("ANNOTATION_INPUT_GATE=PASS rows=1613 unique=1613")

