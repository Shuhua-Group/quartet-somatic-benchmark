#!/usr/bin/env python3
import argparse,csv,glob,hashlib,os,shutil
ap=argparse.ArgumentParser();ap.add_argument("--matched",required=True);ap.add_argument("--old",required=True);ap.add_argument("--out",required=True);a=ap.parse_args()
def read1(p):
 with open(p) as f:return list(csv.DictReader(f,delimiter="\t"))
rows=[]
for model in ("full_default","full_BFGS","variant_only_BFGS"):
 p=os.path.join(a.matched,model+".convergence.tsv")
 if not os.path.isfile(p):
  hits=glob.glob(os.path.join(a.matched,"**","*"+model+"*convergence.tsv"),recursive=True);p=hits[0] if len(hits)==1 else p
 if not os.path.isfile(p): rows.append([model,"MISSING","MISSING","MISSING","MISSING"]);continue
 r=read1(p)[0]; rows.append([model,r.get("pdHess"),r.get("optimizer_code"),r.get("optimizer_message"),r.get("gate")])
with open(os.path.join(a.out,"main_model_failure_diagnostics.tsv"),"w") as f:
 w=csv.writer(f,delimiter="\t");w.writerow(["model","pdHess","optimizer_code","optimizer_message","gate"]);w.writerows(rows)
corrected={r["model"]:r for r in read1(os.path.join(a.out,"main_corrected_model_gate_summary.tsv"))}
if set(corrected)!={"full_default","full_BFGS","variant_only_BFGS"}:
 raise SystemExit("corrected GLMM A audit lacks the three prespecified models")
evidence=[("observation_level_beta_binomial_glmm","variant_only_BFGS","primary estimable GLMM","corrected numerical gate PASS; random intercept for variant; platform-by-lane fixed effects"),("molecular_unit_exact_sensitivity","exact_unit_tests.tsv","unit-level robustness","paired/exact evidence; complementary and not a substitute for GLMM")]
with open(os.path.join(a.out,"evidence_layers.tsv"),"w") as f:
 w=csv.writer(f,delimiter="\t");w.writerow(["layer","artifact","role","interpretation"]);w.writerows(evidence)
unit_dir=os.path.join(a.out,"copy_neutral_exact_unit")
for name in ("exact_unit_tests.tsv","unit_paired_vaf.tsv","unit_sensitivity_contract.tsv"):
 p=os.path.join(unit_dir,name)
 if not os.path.isfile(p): raise SystemExit("missing recomputed copy-neutral exact-unit artifact: "+p)
comp=read1(os.path.join(a.out,"variant_only_coefficient_comparison.status.tsv"))[0]["status"]
cn={r["model"]:r for r in read1(os.path.join(a.out,"copy_neutral_model_gate_summary.tsv"))}
main={r[0]:r for r in rows}; cn_pass=sum(r.get("gate")=="PASS" for r in cn.values())
checks=[("matched_variant_only_corrected_gate",corrected["variant_only_BFGS"]["corrected_gate"]),("coefficient_reproduction",comp),("copy_neutral_glmm_estimability","PASS" if cn_pass>0 else "NONESTIMABLE"),("full_default_corrected_gate",corrected["full_default"]["corrected_gate"]),("full_BFGS_corrected_gate",corrected["full_BFGS"]["corrected_gate"]),("copy_neutral_exact_unit_artifacts","PASS")]
overall="PASS" if checks[0][1]=="PASS" and checks[1][1]=="PASS" and checks[3][1]=="FAIL" and checks[4][1]=="FAIL" and checks[5][1]=="PASS" else "FAIL"
with open(os.path.join(a.out,"GLMM_A_CLOSEOUT_STATUS.tsv"),"w") as f:
 w=csv.writer(f,delimiter="\t");w.writerow(["check","status"]);w.writerows(checks);w.writerow(["overall_closeout",overall])
with open(os.path.join(a.out,"INTERPRETATION.txt"),"w") as f:
 f.write("The prespecified full random-effects model failed the Hessian gate under both default and BFGS optimizers and is frozen as non-estimable. The matched-environment variant-only beta-binomial GLMM is the estimable main model. Copy-neutral GLMM attempts are gated independently; when none passes, copy-neutral likelihood coefficients are not interpreted. Copy-neutral exact molecular-unit tests provide complementary robustness evidence and do not replace a GLMM.\n")
if overall!="PASS": raise SystemExit("closeout gate failed; inspect GLMM_A_CLOSEOUT_STATUS.tsv")
