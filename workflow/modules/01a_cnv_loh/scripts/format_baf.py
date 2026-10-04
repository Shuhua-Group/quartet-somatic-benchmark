#!/usr/bin/env python3
import sys
print('chrom\tpos\tref\talt\tref_count\talt_count\tdepth\tbaf\tbaf_dev')
for line in sys.stdin:
 x=line.rstrip().split('\t')
 if len(x)<6 or ',' not in x[4]: continue
 try: r,a=map(int,x[4].split(',')[:2]); dp=r+a
 except: continue
 if dp<=0: continue
 baf=a/dp
 print(*x[:4],r,a,dp,f'{baf:.8g}',f'{abs(baf-0.5):.8g}',sep='\t')
