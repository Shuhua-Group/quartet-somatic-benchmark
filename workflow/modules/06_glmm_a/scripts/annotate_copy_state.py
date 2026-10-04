#!/usr/bin/env python3
import argparse, csv, gzip, hashlib, os, re, subprocess, tempfile

def sha(path):
    h=hashlib.sha256()
    with open(path,"rb") as f:
        for b in iter(lambda:f.read(1024*1024),b""): h.update(b)
    return h.hexdigest()

def intersect_ids(query, bed):
    p=subprocess.run(["bedtools","intersect","-sorted","-a",query,"-b",bed,"-u"],check=True,text=True,capture_output=True)
    return {line.rstrip().split("\t")[3] for line in p.stdout.splitlines() if line.strip()}

def chrom_key(c):
    m=re.fullmatch(r"chr([0-9]+|X|Y|M|MT)",c)
    if not m: return (1,c)
    x=m.group(1)
    if x.isdigit(): return (0,int(x))
    return (0,{"X":23,"Y":24,"M":25,"MT":25}[x])

ap=argparse.ArgumentParser()
ap.add_argument("--input",required=True); ap.add_argument("--exclude",required=True)
ap.add_argument("--neutral",required=True); ap.add_argument("--output",required=True)
ap.add_argument("--contract",required=True); a=ap.parse_args()
os.makedirs(os.path.dirname(a.output),exist_ok=True)
rows=[]; coords={}
with gzip.open(a.input,"rt",newline="") as f:
    r=csv.DictReader(f,delimiter="\t"); fields=list(r.fieldnames or [])
    for need in ("variant_id","target"):
        if need not in fields: raise SystemExit("missing "+need)
    chrom=next((x for x in ("chrom","chr","CHROM","contig") if x in fields),None)
    pos=next((x for x in ("pos","position","POS") if x in fields),None)
    if not chrom or not pos: raise SystemExit("cannot identify chromosome/position columns")
    for row in r:
        c=row[chrom]; p=int(row[pos]); v=row["variant_id"]
        if p<1: raise SystemExit("invalid 1-based position for "+v)
        cp=(c,p)
        if v in coords and coords[v]!=cp: raise SystemExit("inconsistent coordinates for "+v)
        coords[v]=cp; rows.append(row)
with tempfile.TemporaryDirectory(prefix="quartet_glmm_copy_state_") as td:
    query=os.path.join(td,"variants.bed")
    with open(query,"w") as f:
        for v,(c,p) in sorted(coords.items(),key=lambda x:(chrom_key(x[1][0]),x[1][1],x[0])):
            f.write(f"{c}\t{p-1}\t{p}\t{v}\n")
    excluded=intersect_ids(query,a.exclude); neutral=intersect_ids(query,a.neutral)
overlap=excluded & neutral
if overlap: raise SystemExit(f"canonical BED invariant violated: {len(overlap)} query variants overlap both states")
state={v:("CNV_LOH_EXCLUDED" if v in excluded else "COPY_NEUTRAL_NO_LOH" if v in neutral else "UNASSESSED") for v in coords}
if "copy_state" not in fields: fields.append("copy_state")
counts={}
with gzip.open(a.output,"wt",newline="") as f:
    w=csv.DictWriter(f,fieldnames=fields,delimiter="\t",lineterminator="\n"); w.writeheader()
    for row in rows:
        s=state[row["variant_id"]]; row["copy_state"]=s; counts[s]=counts.get(s,0)+1; w.writerow(row)
with open(a.contract,"w") as f:
    f.write("metric\tvalue\n")
    for k,p in (("input",a.input),("exclude_bed",a.exclude),("neutral_bed",a.neutral),("output",a.output)):
        f.write(f"{k}_sha256\t{sha(p)}\n")
    f.write(f"annotation_engine\tbedtools_intersect_streaming\nrows_total\t{len(rows)}\nvariants_total\t{len(coords)}\n")
    f.write(f"variants_overlapping_both_states\t{len(overlap)}\n")
    for k in sorted(counts): f.write(f"rows_{k}\t{counts[k]}\n")
