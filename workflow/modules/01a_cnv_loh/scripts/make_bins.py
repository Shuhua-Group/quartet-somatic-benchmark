#!/usr/bin/env python3
import argparse
p=argparse.ArgumentParser(); p.add_argument('--fai',required=True); p.add_argument('--size',type=int,required=True); p.add_argument('--chrom',required=True); p.add_argument('--out',required=True); a=p.parse_args()
length=None
with open(a.fai) as f:
    for line in f:
        x=line.rstrip().split('\t')
        if x[0]==a.chrom: length=int(x[1]); break
if length is None: raise SystemExit(f'contig absent from fai: {a.chrom}')
with open(a.out,'w') as w:
    for s in range(0,length,a.size): w.write(f'{a.chrom}\t{s}\t{min(s+a.size,length)}\n')
