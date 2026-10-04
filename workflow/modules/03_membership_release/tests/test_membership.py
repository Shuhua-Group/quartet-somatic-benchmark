#!/usr/bin/env python3
import csv
import os
import sys
from collections import Counter
from pathlib import Path

candidates = []
if len(sys.argv) > 1:
    candidates.append(Path(sys.argv[1]))
if os.environ.get("CROSSWALK"):
    candidates.append(Path(os.environ["CROSSWALK"]))
p = next((x for x in candidates if x.exists()), candidates[0])
if not p.exists():
    print("TEST_REAL_CROSSWALK=SKIP local_fixture_absent")
    raise SystemExit(0)
r = list(csv.DictReader(open(p), delimiter="\t"))
assert len(r) == 1613
assert Counter(x["final_igv_disposition"] for x in r) == Counter({"IGV_PASS":1595,"IGV_HOLD_UNCERTAIN":17,"IGV_REJECT_ARTIFACT":1})
pass_rows = [x for x in r if x["final_igv_disposition"] == "IGV_PASS"]
assert Counter(x["truth_tier"] for x in pass_rows) == Counter({
    "TIER1_REFERENCE_ROBUST":1460,
    "PRIOR_FAMILY_DISCORDANCE_RESOLUTION":98,
    "TIER2_LINEAR_SPECIFIC":21,
    "TIER2_PANGENOME_RESCUED":16,
})
corrected = [x for x in pass_rows if x["truth_tier"] == "PRIOR_FAMILY_DISCORDANCE_RESOLUTION" or x["variant_id"] in {"chr22:22888498:T:A","chrX:122840926:G:T"}]
assert len(corrected) == 100
print("TEST_REAL_CROSSWALK=PASS rows=1613 pass=1595 corrected=100")
