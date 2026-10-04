#!/usr/bin/env python3
import argparse,csv,gzip
from collections import defaultdict
from pathlib import Path

def read_ids(p): return {x.strip() for x in open(p) if x.strip()}
ap=argparse.ArgumentParser()
ap.add_argument("--membership-ids",required=True);ap.add_argument("--scoring-ids",required=True)
ap.add_argument("--target-model",required=True);ap.add_argument("--output",required=True)
a=ap.parse_args();out=Path(a.output);out.mkdir(parents=True,exist_ok=True)
sets={"primary_membership_1558":read_ids(a.membership_ids),"primary_scoring_1192":read_ids(a.scoring_ids)}
if len(sets["primary_membership_1558"])!=1558 or len(sets["primary_scoring_1192"])!=1192: raise SystemExit("GLMM B membership count contract failed")
if not sets["primary_scoring_1192"]<=sets["primary_membership_1558"]: raise SystemExit("scoring is not subset of membership")
allids=sets["primary_membership_1558"]
rows=[]
with gzip.open(a.target_model,"rt",newline="") as h:
    rd=csv.DictReader(h,delimiter="\t")
    for r in rd:
        if r["variant_id"] not in allids or r["target"] not in {"LCL5","LCL6"} or r["counter_status"]!="OK": continue
        try: ref=int(r["ref_count"]);alt=int(r["alt_count"])
        except ValueError: continue
        if ref<0 or alt<0 or ref+alt<=0: continue
        r["ref_count"]=ref;r["alt_count"]=alt;r["depth"]=ref+alt
        r["platform"]="HIFI" if r["platform"] in {"TGS","HIFI"} else r["platform"]
        if r["platform"] not in {"NGS","HIFI"} or r["lane"] not in {"linear","pangenome_cpc1hprc1"}: continue
        rows.append(r)

# Retain only molecular-unit pairs observed in both reference lanes.
lane=defaultdict(set);dup=defaultdict(int)
for r in rows:
    k=(r["variant_id"],r["target"],r["platform"],r["molecular_unit"]);lane[k].add(r["lane"]);dup[(k,r["lane"])]+=1
if any(n!=1 for n in dup.values()): raise SystemExit("duplicate variant/platform/molecular_unit/lane rows")
complete={k for k,v in lane.items() if v=={"linear","pangenome_cpc1hprc1"}}
rows=[r for r in rows if (r["variant_id"],r["target"],r["platform"],r["molecular_unit"]) in complete]
fields=["variant_id","target","platform","lane","molecular_unit","ref_count","alt_count","depth","unit_id","dataset_id"]
for label,ids in sets.items():
    sub=[r for r in rows if r["variant_id"] in ids]
    represented={r["variant_id"] for r in sub};missing=ids-represented
    if missing: raise SystemExit(f"{label} has {len(missing)} variants without paired model rows; first={sorted(missing)[:5]}")
    with gzip.open(out/f"{label}.glmm_b.tsv.gz","wt",newline="") as h:
        wr=csv.DictWriter(h,delimiter="\t",fieldnames=fields,extrasaction="ignore",lineterminator="\n");wr.writeheader();wr.writerows(sub)
    units={r["molecular_unit"] for r in sub};platforms={r["platform"] for r in sub};targets={r["target"] for r in sub}
    if platforms!={"NGS","HIFI"}: raise SystemExit(f"{label} platform contract failed: {platforms}")
    if targets!={"LCL5","LCL6"}: raise SystemExit(f"{label} target contract failed: {targets}")
    with open(out/f"{label}.input_contract.tsv","w") as h:
        h.write("metric\tvalue\n")
        for k,v in [("membership_variants",len(ids)),("represented_variants",len(represented)),("observations",len(sub)),("molecular_units",len(units)),("paired_lanes",2),("platforms",2),("targets",2)]:h.write(f"{k}\t{v}\n")
print(f"GLMM_B_PREPARE=PASS membership_rows={sum(r['variant_id'] in sets['primary_membership_1558'] for r in rows)} scoring_rows={sum(r['variant_id'] in sets['primary_scoring_1192'] for r in rows)}")
