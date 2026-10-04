#!/usr/bin/env python3
import argparse,csv,gzip,math,statistics
from collections import defaultdict
from pathlib import Path

def op(p): return gzip.open(p,"rt",newline="") if str(p).endswith(".gz") else open(p,newline="")
def wilson(x,n,z=1.959963984540054):
    if n==0:return (float("nan"),float("nan"))
    p=x/n;d=1+z*z/n;c=(p+z*z/(2*n))/d;h=z*math.sqrt(p*(1-p)/n+z*z/(4*n*n))/d;return c-h,c+h
ap=argparse.ArgumentParser();ap.add_argument("--registry",required=True);ap.add_argument("--matrix",required=True);ap.add_argument("--target-model",required=True);ap.add_argument("--output",required=True);a=ap.parse_args()
out=Path(a.output);out.mkdir(parents=True,exist_ok=True)
layer={};expected={"PRIMARY_SCORING":1192,"LINEAR_SPECIFIC_SCORING":19,"PANGENOME_RESCUED_SCORING":14}
for r in csv.DictReader(open(a.registry),delimiter="\t"):
    if r["scoring_eligible"]!="1":continue
    if r["release_layer"].startswith("PRIMARY_"):k="PRIMARY_SCORING"
    elif r["release_layer"]=="EXTENSION_LINEAR_SPECIFIC":k="LINEAR_SPECIFIC_SCORING"
    elif r["release_layer"]=="EXTENSION_PANGENOME_RESCUED":k="PANGENOME_RESCUED_SCORING"
    else:continue
    layer[r["variant_id"]]=k
for k,n in expected.items():
    if sum(x==k for x in layer.values())!=n:raise SystemExit(f"layer contract failed {k}")

# Linear-query matrix summary. This is explicitly descriptive for extensions;
# it is not a matched graph-versus-linear caller comparison.
cell=defaultdict(lambda:[0,0])
with op(a.matrix) as h:
    for r in csv.DictReader(h,delimiter="\t"):
        if r["variant_id"] not in layer:continue
        k=(layer[r["variant_id"]],r["platform"],r["target_depth"],r["seed"]);cell[k][0]+=int(r["exact_pass_detected"]);cell[k][1]+=1
with open(out/"linear_query_detection_by_release_layer.tsv","w",newline="") as h:
    fs=["release_layer","platform","target_depth","seed","detected","denominator","fraction","ci95_low","ci95_high","interpretation"]
    w=csv.DictWriter(h,delimiter="\t",fieldnames=fs,lineterminator="\n");w.writeheader()
    for k,(x,n) in sorted(cell.items()):
        lo,hi=wilson(x,n);w.writerow(dict(release_layer=k[0],platform=k[1],target_depth=k[2],seed=k[3],detected=x,denominator=n,fraction=x/n,ci95_low=lo,ci95_high=hi,interpretation="LINEAR_QUERY_DESCRIPTIVE_NOT_MATCHED_REFERENCE_COMPARISON"))

counts=defaultdict(lambda:[0,0,0])
with op(a.target_model) as h:
    for r in csv.DictReader(h,delimiter="\t"):
        vid=r["variant_id"]
        if vid not in layer or r["target"]!="LCL5" or r["counter_status"]!="OK":continue
        p="HIFI" if r["platform"] in {"TGS","HIFI"} else r["platform"]
        if p not in {"NGS","HIFI"} or r["lane"] not in {"linear","pangenome_cpc1hprc1"}:continue
        try:ref=int(r["ref_count"]);alt=int(r["alt_count"])
        except ValueError:continue
        if ref<0 or alt<0 or ref+alt<=0:continue
        z=counts[(vid,p,r["lane"])];z[0]+=ref;z[1]+=alt;z[2]+=1
rows=[]
for vid,k in sorted(layer.items()):
    for p in ("NGS","HIFI"):
        if any((vid,p,l) not in counts for l in ("linear","pangenome_cpc1hprc1")):raise SystemExit(f"missing paired evidence {vid} {p}")
        lr,la,ln=counts[(vid,p,"linear")];gr,ga,gn=counts[(vid,p,"pangenome_cpc1hprc1")]
        lv=la/(la+lr);gv=ga/(ga+gr)
        rows.append(dict(variant_id=vid,release_layer=k,platform=p,linear_ref=lr,linear_alt=la,linear_depth=lr+la,linear_vaf=lv,graph_ref=gr,graph_alt=ga,graph_depth=gr+ga,graph_vaf=gv,graph_minus_linear_vaf=gv-lv,linear_alt_present=int(la>0),graph_alt_present=int(ga>0),linear_support_ge2=int(la>=2),graph_support_ge2=int(ga>=2)))
with open(out/"paired_reference_evidence_by_variant.tsv","w",newline="") as h:
    fs=list(rows[0]);w=csv.DictWriter(h,delimiter="\t",fieldnames=fs,lineterminator="\n");w.writeheader();w.writerows(rows)
summary=[]
for k in expected:
    for p in ("NGS","HIFI"):
        z=[r for r in rows if r["release_layer"]==k and r["platform"]==p];delta=[r["graph_minus_linear_vaf"] for r in z]
        summary.append(dict(release_layer=k,platform=p,variants=len(z),median_graph_minus_linear_vaf=statistics.median(delta),mean_graph_minus_linear_vaf=statistics.fmean(delta),linear_support_ge2=sum(r["linear_support_ge2"] for r in z),graph_support_ge2=sum(r["graph_support_ge2"] for r in z),alt_presence_discordant=sum(r["linear_alt_present"]!=r["graph_alt_present"] for r in z)))
with open(out/"paired_reference_evidence_summary.tsv","w",newline="") as h:
    fs=list(summary[0]);w=csv.DictWriter(h,delimiter="\t",fieldnames=fs,lineterminator="\n");w.writeheader();w.writerows(summary)
with open(out/"STATUS.tsv","w") as h:
    h.write("status\tREFERENCE_SPECIFIC_SENSITIVITY_COMPLETE\nprimary_scoring\t1192\nlinear_specific_scoring\t19\npangenome_rescued_scoring\t14\nquery_reference\tLINEAR_ONLY\nmatched_caller_comparison\tDEFERRED_TO_CALLER_BENCHMARK_MANIFEST\n")
print("REFERENCE_SPECIFIC_SENSITIVITY=PASS primary=1192 linear=19 pangenome=14")
