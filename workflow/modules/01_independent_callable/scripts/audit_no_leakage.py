#!/usr/bin/env python3
import argparse
from pathlib import Path

p = argparse.ArgumentParser()
p.add_argument("--root", required=True)
a = p.parse_args()
root = Path(a.root)
forbidden = (
    "HIGH_CONF_BED", "CORE_DIPLOID_BED", "GERMLINE_VCF",
    "IGV_REVIEW", "CANDIDATE_BED", "TRUTH_VCF",
)
paths = [root / "run.sh", root / "lib", root / "stages", root / "slurm", root / "scripts", root / "config" / "project.env"]
bad = []
for pth in paths:
    files = [pth] if pth.is_file() else sorted(x for x in pth.rglob("*") if x.is_file())
    for f in files:
        if f.suffix not in {".py", ".sh", ".sbatch", ".env"} and f.name not in {"run.sh", "project.env"}:
            continue
        if f.name == "audit_no_leakage.py":
            continue
        text = f.read_text(errors="replace")
        for token in forbidden:
            if token in text:
                bad.append(f"{f.relative_to(root)}\t{token}")
if bad:
    raise SystemExit("forbidden positive-input dependency:\n" + "\n".join(bad))
print("NO_LEAKAGE_GATE=PASS forbidden_dependencies=0")
