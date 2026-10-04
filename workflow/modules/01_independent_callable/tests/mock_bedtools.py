#!/usr/bin/env python3
import sys

def read_bed(path):
    fh = sys.stdin if path == "-" else open(path)
    rows = []
    for line in fh:
        if not line.strip() or line.startswith("#"):
            continue
        f = line.rstrip().split("\t")
        rows.append((f[0], int(f[1]), int(f[2]), f))
    if fh is not sys.stdin:
        fh.close()
    return rows

def opt(args, name):
    i = args.index(name)
    return args[i + 1]

def merged(rows):
    rows = sorted(rows, key=lambda x: (x[0], x[1], x[2]))
    out = []
    for c, s, e, f in rows:
        if out and out[-1][0] == c and s <= out[-1][2]:
            out[-1] = (c, out[-1][1], max(out[-1][2], e), [c, str(out[-1][1]), str(max(out[-1][2], e))])
        else:
            out.append((c, s, e, [c, str(s), str(e)]))
    return out

def overlaps(a, b):
    return a[0] == b[0] and a[1] < b[2] and b[1] < a[2]

cmd, args = sys.argv[1], sys.argv[2:]
if cmd == "sort":
    for _, _, _, f in sorted(read_bed(opt(args, "-i")), key=lambda x: (x[0], x[1], x[2])):
        print("\t".join(f))
elif cmd == "merge":
    for c, s, e, _ in merged(read_bed(opt(args, "-i"))):
        print(c, s, e, sep="\t")
elif cmd == "intersect":
    aa, bb = read_bed(opt(args, "-a")), read_bed(opt(args, "-b"))
    unique, with_overlap = "-u" in args, "-wo" in args
    for x in aa:
        hits = [y for y in bb if overlaps(x, y)]
        if unique:
            if hits:
                print("\t".join(x[3]))
        elif with_overlap:
            for y in hits:
                n = min(x[2], y[2]) - max(x[1], y[1])
                print("\t".join(x[3] + y[3] + [str(n)]))
        else:
            for y in hits:
                print(x[0], max(x[1], y[1]), min(x[2], y[2]), sep="\t")
elif cmd == "subtract":
    aa, bb = read_bed(opt(args, "-a")), read_bed(opt(args, "-b"))
    for x in aa:
        parts = [(x[1], x[2])]
        for y in bb:
            if x[0] != y[0]:
                continue
            nxt = []
            for s, e in parts:
                if y[2] <= s or y[1] >= e:
                    nxt.append((s, e))
                else:
                    if s < y[1]: nxt.append((s, y[1]))
                    if y[2] < e: nxt.append((y[2], e))
            parts = nxt
        for s, e in parts:
            if e > s: print(x[0], s, e, sep="\t")
elif cmd == "multiinter":
    files = args[args.index("-i") + 1:]
    data = [read_bed(f) for f in files]
    chroms = sorted({r[0] for rows in data for r in rows})
    for c in chroms:
        points = sorted({p for rows in data for r in rows if r[0] == c for p in (r[1], r[2])})
        for s, e in zip(points, points[1:]):
            ids = [i + 1 for i, rows in enumerate(data) if any(r[0] == c and r[1] <= s and r[2] >= e for r in rows)]
            if ids:
                print(c, s, e, len(ids), ",".join(map(str, ids)), sep="\t")
else:
    raise SystemExit(f"unsupported mock bedtools command: {cmd}")
