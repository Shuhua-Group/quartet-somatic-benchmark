#!/usr/bin/env python3
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "scripts"))
from common import exact_one_sided_ci
from classify_candidates import relative_scope_status

_, upper_191 = exact_one_sided_ci(0, 191, 0.99)
assert 0.02 < upper_191 < 0.05
assert relative_scope_status(
    {"NGS": "NO_ALT", "TGS": "NO_ALT"},
    {"NGS": {"vaf": 0.0}, "TGS": {"vaf": 0.0}},
    {"lower": 0.0, "upper": upper_191}, 0.02, 0.05, 0.10,
) == "BELOW_BENCHMARK_SCOPE"

_, upper_300 = exact_one_sided_ci(0, 300, 0.99)
assert upper_300 <= 0.02
assert relative_scope_status(
    {"NGS": "NO_ALT", "TGS": "NO_ALT"},
    {"NGS": {"vaf": 0.0}, "TGS": {"vaf": 0.0}},
    {"lower": 0.0, "upper": upper_300}, 0.02, 0.05, 0.10,
) == "STRICT_NEGATIVE"
print("CANDIDATE_DECISION_CORE=PASS")
