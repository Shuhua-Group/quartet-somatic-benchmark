#!/usr/bin/env python3
import argparse,csv,json,ssl,time,urllib.request,urllib.error
from pathlib import Path
ENDPOINT="https://rest.ensembl.org/vep/human/region?canonical=1&mane=1&numbers=1&protein=1&symbol=1&hgvs=1"
METADATA_ENDPOINT="https://rest.ensembl.org/info/data?content-type=application/json"
def vstr(r):
    c=r['chrom'].removeprefix('chr'); p=int(r['pos']); return f"{c} {p} {p+len(r['ref'])-1} {r['ref']}/{r['alt']} 1"
def ssl_context():
    # Match the previously audited HapMap online-VEP route on macOS while
    # retaining certificate verification. Never fall back to an unverified TLS
    # context.
    pem = Path('/etc/ssl/cert.pem')
    return ssl.create_default_context(cafile=str(pem)) if pem.is_file() else ssl.create_default_context()
def post(vs):
    q=urllib.request.Request(ENDPOINT,data=json.dumps({'variants':vs}).encode(),headers={'Content-Type':'application/json','Accept':'application/json'},method='POST')
    for n in range(6):
        try:
            with urllib.request.urlopen(q,timeout=180,context=ssl_context()) as z:return json.load(z)
        except (urllib.error.URLError,urllib.error.HTTPError,TimeoutError):
            if n==5: raise
            time.sleep(2**n)
def get_metadata():
    q=urllib.request.Request(METADATA_ENDPOINT,headers={'Accept':'application/json'})
    with urllib.request.urlopen(q,timeout=180,context=ssl_context()) as z:return json.load(z)
def summary(x):
    tx=x.get('transcript_consequences',[]); cv=x.get('colocated_variants',[])
    join=lambda xs:','.join(sorted({str(y) for y in xs if y not in ('',None)}))
    af=[]
    for c in cv:
        for a in c.get('frequencies',{}).values():
            if a.get('gnomadg') is not None: af.append(float(a['gnomadg']))
    return {'vep_most_severe_consequence':x.get('most_severe_consequence',''),'vep_impact':join(t.get('impact') for t in tx),'vep_gene_symbols':join(t.get('gene_symbol') for t in tx),'vep_gene_ids':join(t.get('gene_id') for t in tx),'vep_transcript_consequences':join(q for t in tx for q in t.get('consequence_terms',[])),'vep_canonical_genes':join((t.get('gene_symbol') or t.get('gene_id')) for t in tx if t.get('canonical')==1),'vep_mane_select':join(t.get('mane_select') for t in tx),'vep_hgvsc':join(t.get('hgvsc') for t in tx),'vep_hgvsp':join(t.get('hgvsp') for t in tx),'vep_known_rsids':join(c.get('id') for c in cv if str(c.get('id','')).startswith('rs')),'vep_gnomadg_af_max':str(max(af)) if af else ''}
def main():
    p=argparse.ArgumentParser();p.add_argument('input',type=Path);p.add_argument('output',type=Path);p.add_argument('--raw-json',type=Path,required=True);p.add_argument('--metadata-json',type=Path,required=True);p.add_argument('--batch-size',type=int,default=180);a=p.parse_args()
    metadata=get_metadata();a.metadata_json.write_text(json.dumps({'vep_endpoint':ENDPOINT,'metadata_endpoint':METADATA_ENDPOINT,'ensembl':metadata},indent=2,sort_keys=True)+'\n')
    rows=list(csv.DictReader(a.input.open(),delimiter='\t')); ann={}; raw=[]
    for i in range(0,len(rows),a.batch_size):
        part=rows[i:i+a.batch_size]; got=post([vstr(r) for r in part]); raw+=got
        for x in got: ann[x['input']]=summary(x)
        print(f"VEP_PROGRESS={min(i+len(part),len(rows))}/{len(rows)}",flush=True)
    fields=list(rows[0])+list(next(iter(ann.values())))
    with a.output.open('w',newline='') as h:
        w=csv.DictWriter(h,fieldnames=fields,delimiter='\t',lineterminator='\n');w.writeheader()
        for r in rows:
            o=dict(r);o.update(ann.get(vstr(r),{k:'' for k in fields if k.startswith('vep_')}));w.writerow(o)
    a.raw_json.write_text(json.dumps(raw,indent=2,sort_keys=True)+'\n')
    if len(ann)!=len(rows): raise SystemExit(f"ERROR VEP response closure {len(ann)}/{len(rows)}")
    print(f"VEP_GATE=PASS rows={len(rows)} metadata_recorded=YES")
if __name__=='__main__':main()
