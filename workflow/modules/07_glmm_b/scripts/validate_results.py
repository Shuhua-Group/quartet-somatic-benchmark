#!/usr/bin/env python3
import argparse
import csv
import math

parser = argparse.ArgumentParser()
parser.add_argument("--observed", required=True)
parser.add_argument("--expected", required=True)
args = parser.parse_args()
with open(args.observed) as handle:
    observed = {(row["target"], row["platform"]): row for row in csv.DictReader(handle, delimiter="\t")}
with open(args.expected) as handle:
    expected = {(row["target"], row["platform"]): row for row in csv.DictReader(handle, delimiter="\t")}
if observed.keys() != expected.keys() or len(observed) != 4:
    raise SystemExit("RESULT_VALIDATION=FAIL stratum keys")
for key, exp in expected.items():
    obs = observed[key]
    if int(obs["n_technical_molecular_units"]) != int(exp["n_technical_molecular_units"]):
        raise SystemExit(f"RESULT_VALIDATION=FAIL unit count {key}")
    for field in ("estimate", "p_two_sided_exact", "p_holm_four_strata"):
        if not math.isclose(float(obs[field]), float(exp[field]), rel_tol=1e-12, abs_tol=1e-15):
            raise SystemExit(f"RESULT_VALIDATION=FAIL {key} {field} observed={obs[field]} expected={exp[field]}")
    low = float(obs["bootstrap_ci95_low"])
    high = float(obs["bootstrap_ci95_high"])
    if not (math.isfinite(low) and math.isfinite(high) and low <= float(obs["estimate"]) <= high):
        raise SystemExit(f"RESULT_VALIDATION=FAIL bootstrap interval {key}")
print("EXACT_UNIT_RESULT_VALIDATION=PASS strata=4")
