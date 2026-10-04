#!/usr/bin/env python3
import argparse,bisect,csv,gzip,os,statistics
p=argparse.ArgumentParser()
for x in ['depth','baf','depth-seg','baf-seg','out']: p.add_argument('--'+x,required=True)
p.add_argument('--min-bins',type=int); p.add_argument('--min-hets',type=int); p.add_argument('--diploid',type=float); p.add_argument('--gain',type=float); p.add_argument('--loss',type=float); p.add_argument('--loh',type=float); a=p.parse_args()
def tab(path):
 op=gzip.open if path.endswith('.gz') else open
 with op(path,'rt') as f: return list(csv.DictReader(f,delimiter='\t'))
D=tab(a.depth); B=tab(a.baf); DS=tab(a.depth_seg); BS=tab(a.baf_seg) if os.path.exists(a.baf_seg) else []
dg={}; bg={}; bounds={}
for x in D: dg.setdefault(x['chrom'],[]).append(x)
for x in B: bg.setdefault(x['chrom'],[]).append(x)
for x in DS+BS:
 c=x.get('chrom') or x.get('chromosome'); bounds.setdefault(c,set()).update([int(float(x['loc.start']))-1,int(float(x['loc.end']))])
out=[]
for c in sorted(bounds):
 q=sorted(bounds[c])
 for st,en in zip(q,q[1:]):
  if en<=st: continue
  dx=[x for x in dg.get(c,[]) if int(x['start'])<en and int(x['end'])>st]
  bx=[x for x in bg.get(c,[]) if st<int(x['pos'])<=en]
  dv=[float(x['LCL5_log2_self']) for x in dx]; pv=[float(x['LCL5_vs_parent_log2']) for x in dx]; bv=[float(x['baf_dev']) for x in bx]
  log2=statistics.median(dv) if dv else float('nan'); plog2=statistics.median(pv) if pv else float('nan'); bd=statistics.median(bv) if bv else float('nan')
  if len(dv)<a.min_bins: state='UNCERTAIN'
  elif log2>=a.gain: state='CN_GAIN'
  elif log2<=a.loss: state='CN_LOSS'
  elif len(bv)>=a.min_hets and bd>=a.loh: state='CNLOH_LOH'
  elif abs(log2)<=a.diploid and len(bv)>=a.min_hets and bd<a.loh: state='DIPLOID'
  else: state='UNCERTAIN'
  out.append([c,st,en,len(dv),len(bv),log2,plog2,bd,state])
with open(a.out,'w') as w:
 z=csv.writer(w,delimiter='\t',lineterminator='\n'); z.writerow(['chrom','start','end','n_bins','n_hets','median_log2_self','median_log2_vs_parents_QC','median_baf_dev','state']); z.writerows(out)
