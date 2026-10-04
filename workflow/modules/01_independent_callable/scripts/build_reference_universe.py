#!/usr/bin/env python3
import argparse
import hashlib
import re
from pathlib import Path

p = argparse.ArgumentParser()
p.add_argument("--fasta", required=True)
p.add_argument("--fai", required=True)
p.add_argument("--chromosomes", required=True)
p.add_argument("--outdir", required=True)
p.add_argument("--expected-chromosomes", type=int, default=23)
a = p.parse_args()

chroms = [x.strip() for x in open(a.chromosomes) if x.strip()]
if len(chroms) != a.expected_chromosomes or len(set(chroms)) != a.expected_chromosomes:
    raise SystemExit(f"chromosome contract must contain {a.expected_chromosomes} unique records")
fai = {}
for line in open(a.fai):
    f = line.rstrip().split("\t")
    if len(f) >= 2:
        fai[f[0]] = int(f[1])
for c in chroms:
    if c not in fai or fai[c] <= 0:
        raise SystemExit(f"missing/invalid FAI contig: {c}")

out = Path(a.outdir)
per = out / "universe_by_chrom"
per.mkdir(parents=True, exist_ok=True)
handles = {c: open(per / f"{c}.bed", "w") for c in chroms}
master = open(out / "reference_primary_acgt_universe.bed", "w")
stats = {c: {"length": fai[c], "acgt": 0, "intervals": 0} for c in chroms}
selected = set(chroms)
current = None
pos = 0
run_start = None
run_end = None
acgt_re = re.compile(b"[ACGTacgt]+")

def emit(c, start, end):
    if start is None or end is None or end <= start:
        return
    row = f"{c}\t{start}\t{end}\n"
    handles[c].write(row)
    master.write(row)
    stats[c]["acgt"] += end - start
    stats[c]["intervals"] += 1

def close_contig():
    global run_start, run_end
    if current in selected:
        emit(current, run_start, run_end)
        if pos != fai[current]:
            raise SystemExit(f"FASTA/FAI length mismatch for {current}: {pos} != {fai[current]}")
    run_start = run_end = None

with open(a.fasta, "rb") as fh:
    for raw in fh:
        if raw.startswith(b">"):
            close_contig()
            current = raw[1:].split(None, 1)[0].decode()
            pos = 0
            continue
        seq = raw.strip()
        if current in selected:
            for m in acgt_re.finditer(seq):
                s, e = pos + m.start(), pos + m.end()
                if run_end == s:
                    run_end = e
                else:
                    emit(current, run_start, run_end)
                    run_start, run_end = s, e
        pos += len(seq)
close_contig()
for h in handles.values():
    h.close()
master.close()

with open(out / "reference_universe_contract.tsv", "w") as w:
    w.write("chrom\treference_bp\tacgt_bp\tnon_acgt_bp\tintervals\n")
    for c in chroms:
        s = stats[c]
        if s["acgt"] <= 0 or s["intervals"] <= 0:
            raise SystemExit(f"empty ACGT universe: {c}")
        w.write(f'{c}\t{s["length"]}\t{s["acgt"]}\t{s["length"]-s["acgt"]}\t{s["intervals"]}\n')
    w.write(f'TOTAL\t{sum(fai[c] for c in chroms)}\t{sum(stats[c]["acgt"] for c in chroms)}\t{sum(fai[c]-stats[c]["acgt"] for c in chroms)}\t{sum(stats[c]["intervals"] for c in chroms)}\n')

digest = hashlib.sha256(open(out / "reference_primary_acgt_universe.bed", "rb").read()).hexdigest()
print(f"REFERENCE_UNIVERSE=PASS chromosomes={a.expected_chromosomes} sha256={digest}")
