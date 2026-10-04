#!/usr/bin/env python3
import argparse

p = argparse.ArgumentParser()
p.add_argument("--input", required=True)
p.add_argument("--fai", required=True)
p.add_argument("--chromosomes", required=True)
p.add_argument("--output", required=True)
a = p.parse_args()

chroms = [x.strip() for x in open(a.chromosomes) if x.strip()]
rank = {c: i for i, c in enumerate(chroms)}
lengths = {f[0]: int(f[1]) for f in (line.rstrip().split("\t") for line in open(a.fai)) if len(f) >= 2}
rows = []
clipped = 0
for n, line in enumerate(open(a.input), 1):
    if not line.strip() or line.startswith("#"):
        continue
    f = line.rstrip().split("\t")
    if len(f) < 4 or f[0] not in rank:
        continue
    try:
        s, e = int(f[1]), int(f[2])
    except ValueError:
        raise SystemExit(f"invalid copy-state BED line {n}")
    old = (s, e)
    s, e = max(0, s), min(lengths[f[0]], e)
    clipped += int(old != (s, e))
    if e > s:
        state = f[3].strip()
        if not state:
            raise SystemExit(f"empty copy state line {n}")
        rows.append((rank[f[0]], f[0], s, e, state))
rows.sort()
previous = None
for _, c, s, e, state in rows:
    if previous and previous[0] == c and s < previous[2]:
        raise SystemExit(f"overlapping copy-state segments: {previous} versus {(c,s,e,state)}")
    previous = (c, s, e, state)
if not rows:
    raise SystemExit("empty copy-state output")
with open(a.output, "w") as w:
    for _, c, s, e, state in rows:
        w.write(f"{c}\t{s}\t{e}\t{state}\n")
print(f"COPY_STATE_NORMALIZATION=PASS records={len(rows)} clipped={clipped}")
