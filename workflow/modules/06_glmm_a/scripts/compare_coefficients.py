#!/usr/bin/env python3
import argparse, csv, math, os, sys

def read_tsv(path):
    with open(path, newline="") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))

def find_file(directory, preferred, suffix):
    p = os.path.join(directory, preferred)
    if os.path.isfile(p): return p
    hits=[]
    for root, _, files in os.walk(directory):
        hits += [os.path.join(root,x) for x in files if x.endswith(suffix) and "variant" in x.lower() and "BFGS".lower() in x.lower()]
    if len(hits) != 1:
        raise SystemExit(f"Expected exactly one variant-only coefficient file in {directory}; found {hits}")
    return hits[0]

ap=argparse.ArgumentParser()
ap.add_argument("--matched", required=True); ap.add_argument("--old", required=True)
ap.add_argument("--out", required=True); ap.add_argument("--abs-tol",type=float,default=1e-10); ap.add_argument("--rel-tol",type=float,default=1e-8)
a=ap.parse_args()
newp=find_file(a.matched,"variant_only_BFGS.coefficients.tsv","coefficients.tsv")
oldp=find_file(a.old,"model_A.variant_only.BFGS.coefficients.tsv","coefficients.tsv")
new={r["term"]:r for r in read_tsv(newp)}; old={r["term"]:r for r in read_tsv(oldp)}
cols=[c for c in ["Estimate","Std. Error","z value","Pr(>|z|)","odds_ratio","ci95_low","ci95_high"] if c in next(iter(new.values())) and c in next(iter(old.values()))]
rows=[]; overall=True
for term in sorted(set(new)|set(old)):
    if term not in new or term not in old:
        rows.append([term,"TERM_PRESENT",str(term in old),str(term in new),"NA","NA","FAIL"]); overall=False; continue
    for c in cols:
        try: x=float(old[term][c]); y=float(new[term][c])
        except ValueError: x=y=float("nan")
        diff=abs(y-x); tol=max(a.abs_tol,a.rel_tol*max(abs(x),abs(y),1.0)); ok=(math.isnan(x) and math.isnan(y)) or diff<=tol
        rows.append([term,c,repr(x),repr(y),repr(diff),repr(tol),"PASS" if ok else "FAIL"]); overall &= ok
os.makedirs(a.out,exist_ok=True)
with open(os.path.join(a.out,"variant_only_coefficient_comparison.tsv"),"w",newline="") as fh:
    w=csv.writer(fh,delimiter="\t"); w.writerow(["term","metric","old","matched","abs_diff","tolerance","gate"]); w.writerows(rows)
with open(os.path.join(a.out,"variant_only_coefficient_comparison.status.tsv"),"w") as fh:
    fh.write("check\tstatus\told_file\tmatched_file\ncoefficient_reproduction\t%s\t%s\t%s\n" % ("PASS" if overall else "FAIL",oldp,newp))
sys.exit(0 if overall else 2)
