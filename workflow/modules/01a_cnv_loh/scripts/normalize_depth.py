#!/usr/bin/env python3
import argparse,csv,gzip,math,statistics
p=argparse.ArgumentParser(); p.add_argument('--input',required=True); p.add_argument('--out',required=True); a=p.parse_args()
with gzip.open(a.input,'rt') as f: rows=list(csv.DictReader(f,delimiter='\t'))
auto=[r for r in rows if r['chrom']!='chrX' and float(r['LCL5_depth'])>0 and float(r['LCL7_depth'])>0 and float(r['LCL8_depth'])>0]
med={s:statistics.median(float(r[s+'_depth']) for r in auto) for s in ('LCL5','LCL7','LCL8')}
with gzip.open(a.out,'wt') as w:
 field=list(rows[0])+['LCL5_log2_self','LCL5_vs_parent_log2']
 z=csv.DictWriter(w,fieldnames=field,delimiter='\t',lineterminator='\n'); z.writeheader()
 for r in rows:
  n5=(float(r['LCL5_depth'])+0.1)/(med['LCL5']+0.1)
  n7=(float(r['LCL7_depth'])+0.1)/(med['LCL7']+0.1)
  n8=(float(r['LCL8_depth'])+0.1)/(med['LCL8']+0.1)
  r['LCL5_log2_self']=f'{math.log2(n5):.8g}'
  r['LCL5_vs_parent_log2']=f'{math.log2(n5/((n7+n8)/2)):.8g}'
  z.writerow(r)
