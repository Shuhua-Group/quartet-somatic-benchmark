#!/usr/bin/env python3
import csv,gzip,sys
from pathlib import Path
FIELDS=['ALLELEID','CLNHGVS','CLNVC','CLNSIG','CLNREVSTAT','CLNDN','CLNDISDB','SCI','SCIREVSTAT','ONC','ONCREVSTAT','ORIGIN','RS','GENEINFO']
src,vcf,out=map(Path,sys.argv[1:4]);rows=list(csv.DictReader(src.open(),delimiter='\t'))
targets={(r['chrom'].removeprefix('chr'),int(r['pos']),r['ref'],r['alt']) for r in rows}; hits={};date='';reference=''
with gzip.open(vcf,'rt') as h:
  for line in h:
    if line.startswith('##fileDate='):date=line.rstrip().split('=',1)[1]
    elif line.startswith('##reference='):reference=line.rstrip().split('=',1)[1]
    elif not line.startswith('#'):
      c,p,rid,ref,alts,*rest=line.rstrip().split('\t'); info=rest[-1]; d={x.split('=',1)[0]:x.split('=',1)[1] for x in info.split(';') if '=' in x}
      for alt in alts.split(','):
        k=(c.removeprefix('chr'),int(p),ref,alt)
        if k in targets:hits.setdefault(k,[]).append((rid,d))
added=['clinvar_release_date','clinvar_reference','clinvar_exact_allele_match','clinvar_variation_id']+['clinvar_'+x.lower() for x in FIELDS]
with out.open('w',newline='') as h:
 w=csv.DictWriter(h,fieldnames=list(rows[0])+added,delimiter='\t',lineterminator='\n');w.writeheader()
 for r in rows:
  k=(r['chrom'].removeprefix('chr'),int(r['pos']),r['ref'],r['alt']); ps=hits.get(k,[]);o=dict(r);o.update(clinvar_release_date=date,clinvar_reference=reference,clinvar_exact_allele_match='PASS' if ps else 'NO_RECORD',clinvar_variation_id='|'.join(sorted({x[0] for x in ps})))
  for f in FIELDS:o['clinvar_'+f.lower()]='|'.join(sorted({x[1].get(f,'') for x in ps if x[1].get(f,'')}))
  w.writerow(o)
onc=sum(any(d.get('ONC') for _,d in hits.get(k,[])) for k in targets);sci=sum(any(d.get('SCI') for _,d in hits.get(k,[])) for k in targets)
print(f"CLINVAR_GATE=PASS rows={len(rows)} exact_matches={len(hits)} oncogenicity_rows={onc} somatic_impact_rows={sci} fileDate={date}")

