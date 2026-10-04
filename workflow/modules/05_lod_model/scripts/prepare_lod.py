#!/usr/bin/env python3
import argparse,csv,gzip,math
from collections import defaultdict,Counter
from pathlib import Path

def opener(path,mode="rt"):
    return gzip.open(path,mode,newline="") if str(path).endswith(".gz") else open(path,mode,newline="")

ap=argparse.ArgumentParser()
ap.add_argument("--ids",required=True)
ap.add_argument("--registry",required=True)
ap.add_argument("--matrix",required=True)
ap.add_argument("--target-model",required=True)
ap.add_argument("--output",required=True)
a=ap.parse_args()
out=Path(a.output); out.mkdir(parents=True,exist_ok=True)
ids={x.strip() for x in open(a.ids) if x.strip()}
if len(ids)!=1192: raise SystemExit(f"primary scoring ID contract failed: {len(ids)}")
reg={r["variant_id"]:r for r in csv.DictReader(open(a.registry),delimiter="\t") if r["variant_id"] in ids}
if set(reg)!=ids: raise SystemExit("registry/ID mismatch")

# Canonical VAF is frozen independently of query detection: pooled LCL5 linear-lane
# counts across all complete molecular units, separately for NGS and HiFi/TGS.
counts=defaultdict(lambda:[0,0,0])
with opener(a.target_model) as h:
    rd=csv.DictReader(h,delimiter="\t")
    required={"variant_id","target","platform","lane","molecular_unit","ref_count","alt_count","counter_status"}
    if not required.issubset(rd.fieldnames or []): raise SystemExit("target model column contract failed")
    for r in rd:
        vid=r["variant_id"]
        if vid not in ids or r["target"]!="LCL5" or r["lane"]!="linear" or r["counter_status"]!="OK": continue
        platform="HIFI" if r["platform"] in {"TGS","HIFI"} else r["platform"]
        if platform not in {"NGS","HIFI"}: continue
        try: ref=int(r["ref_count"]); alt=int(r["alt_count"])
        except ValueError: continue
        if ref<0 or alt<0 or ref+alt<=0: continue
        key=(vid,platform); counts[key][0]+=ref; counts[key][1]+=alt; counts[key][2]+=1
missing=[(v,p) for v in ids for p in ("NGS","HIFI") if (v,p) not in counts]
if missing: raise SystemExit(f"canonical VAF missing for {len(missing)} variant/platform pairs; first={missing[:5]}")

matrix_rows=[]; states=Counter(); cells=set()
with opener(a.matrix) as h:
    rd=csv.DictReader(h,delimiter="\t")
    required={"variant_id","platform","target_depth","seed","exact_pass_detected","call_state","task_id","design_cell"}
    if not required.issubset(rd.fieldnames or []): raise SystemExit("LOD matrix column contract failed")
    fields=list(rd.fieldnames)+["canonical_ref_count","canonical_alt_count","canonical_depth","canonical_vaf","analysis_layer"]
    for r in rd:
        if r["variant_id"] not in ids: continue
        platform="HIFI" if r["platform"] in {"TGS","HIFI"} else r["platform"]
        ref,alt,nunits=counts[(r["variant_id"],platform)]
        r.update({
            "canonical_ref_count":ref,"canonical_alt_count":alt,"canonical_depth":ref+alt,
            "canonical_vaf":format(alt/(ref+alt),".17g"),"analysis_layer":"PRIMARY_SCORING_1192",
        })
        matrix_rows.append(r); states[r["call_state"]]+=1
        cells.add((platform,r["target_depth"],r["seed"]))
if len(matrix_rows)!=1192*17: raise SystemExit(f"filtered matrix rows={len(matrix_rows)} expected={1192*17}")
if len(cells)!=17: raise SystemExit(f"design cell count={len(cells)} expected=17")

matrix_out=out/"formal_lod_primary_1192.tsv.gz"
with gzip.open(matrix_out,"wt",newline="") as h:
    wr=csv.DictWriter(h,delimiter="\t",fieldnames=fields,lineterminator="\n"); wr.writeheader(); wr.writerows(matrix_rows)

with open(out/"canonical_vaf_estimand.tsv","w",newline="") as h:
    fields2=["variant_id","platform","pooled_ref_count","pooled_alt_count","pooled_depth","canonical_vaf","molecular_unit_rows"]
    wr=csv.DictWriter(h,delimiter="\t",fieldnames=fields2,lineterminator="\n");wr.writeheader()
    for vid in sorted(ids):
        for p in ("NGS","HIFI"):
            ref,alt,n=counts[(vid,p)];wr.writerow(dict(variant_id=vid,platform=p,pooled_ref_count=ref,pooled_alt_count=alt,pooled_depth=ref+alt,canonical_vaf=format(alt/(ref+alt),".17g"),molecular_unit_rows=n))

with open(out/"preparation_contract.tsv","w") as h:
    h.write("metric\tvalue\n")
    for k,v in [("truth_denominator",1192),("matrix_rows",len(matrix_rows)),("genome_wide_design_cells",17),("canonical_variant_platform_pairs",len(counts)),("vaf_estimand","PLATFORM_SPECIFIC_POOLED_LCL5_LINEAR_ALT_OVER_DEPTH"),("detection_definition","EXACT_ALLELE_AND_FILTER_PASS")]: h.write(f"{k}\t{v}\n")
print(f"LOD_PREPARE=PASS truth=1192 rows={len(matrix_rows)} cells=17")
