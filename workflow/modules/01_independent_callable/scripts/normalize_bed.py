#!/usr/bin/env python3
import argparse

p = argparse.ArgumentParser()
p.add_argument("--input", required=True)
p.add_argument("--fai", required=True)
p.add_argument("--chromosomes", required=True)
p.add_argument("--output", required=True)
p.add_argument("--label", required=True)
a = p.parse_args()

chroms = [x.strip() for x in open(a.chromosomes) if x.strip()]
rank = {c: i for i, c in enumerate(chroms)}
lengths = {}
for line in open(a.fai):
    f = line.rstrip().split("\t")
    if len(f) >= 2:
        lengths[f[0]] = int(f[1])
rows = []
clipped_n = clipped_bp = 0
for n, line in enumerate(open(a.input), 1):
    if not line.strip() or line.startswith("#"):
        continue
    f = line.rstrip().split("\t")
    if len(f) < 3 or f[0] not in rank:
        continue
    try:
        s, e = int(f[1]), int(f[2])
    except ValueError:
        raise SystemExit(f"invalid BED coordinates line {n}: {line.rstrip()}")
    old_s, old_e = s, e
    s, e = max(0, s), min(lengths[f[0]], e)
    if s != old_s or e != old_e:
        clipped_n += 1
        clipped_bp += abs(s-old_s) + abs(old_e-e)
    if e > s:
        rows.append((rank[f[0]], f[0], s, e))
rows.sort()
merged = []
for _, c, s, e in rows:
    if merged and merged[-1][0] == c and s <= merged[-1][2]:
        merged[-1] = (c, merged[-1][1], max(merged[-1][2], e))
    else:
        merged.append((c, s, e))
if not merged:
    raise SystemExit(f"empty normalized BED: {a.label}")
with open(a.output, "w") as w:
    for row in merged:
        w.write("\t".join(map(str, row)) + "\n")
print(f"NORMALIZE_BED=PASS label={a.label} input={len(rows)} output={len(merged)} clipped_intervals={clipped_n} clipped_bp={clipped_bp}")
