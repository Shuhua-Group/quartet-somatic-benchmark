#!/usr/bin/env python3
import argparse
import sys

p = argparse.ArgumentParser()
p.add_argument("--minimum", type=int, required=True)
p.add_argument("--maximum", type=float, required=True)
a = p.parse_args()
active = None
start = None
previous = None

def flush():
    global start
    if start is not None:
        print(active, start, previous, sep="\t")
        start = None

for line in sys.stdin:
    f = line.rstrip().split("\t")
    if len(f) < 3:
        continue
    chrom, pos_s, depth_s = f[:3]
    pos, depth = int(pos_s), int(depth_s)
    passing = a.minimum <= depth <= a.maximum
    contiguous = chrom == active and previous is not None and pos == previous + 1
    if passing:
        if start is None or not contiguous:
            flush()
            active, start = chrom, pos - 1
        previous = pos
    else:
        flush()
        active, previous = chrom, pos
flush()
