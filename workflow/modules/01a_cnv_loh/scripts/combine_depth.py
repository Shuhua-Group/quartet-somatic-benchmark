#!/usr/bin/env python3
import argparse,gzip
p=argparse.ArgumentParser(); p.add_argument('--chrom'); p.add_argument('--lcl5'); p.add_argument('--lcl7'); p.add_argument('--lcl8'); p.add_argument('--out'); a=p.parse_args()
def read(path):
 d=[]
 with gzip.open(path,'rt') as f:
  for z in f:
   x=z.rstrip().split('\t'); d.append((x[0],int(x[1]),int(x[2]),float(x[3])))
 return d
x,y,z=read(a.lcl5),read(a.lcl7),read(a.lcl8)
if not(len(x)==len(y)==len(z)): raise SystemExit('bin count mismatch')
with gzip.open(a.out,'wt') as w:
 w.write('chrom\tstart\tend\tLCL5_depth\tLCL7_depth\tLCL8_depth\tparent_depth_cv\n')
 for r5,r7,r8 in zip(x,y,z):
  if r5[:3]!=r7[:3] or r5[:3]!=r8[:3]: raise SystemExit('coordinate mismatch')
  pm=(r7[3]+r8[3])/2; cv=abs(r7[3]-r8[3])/(pm+0.1)
  w.write('%s\t%d\t%d\t%.6g\t%.6g\t%.6g\t%.8g\n'%(*r5[:3],r5[3],r7[3],r8[3],cv))
