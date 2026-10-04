#!/usr/bin/env python3
import importlib.util
from pathlib import Path

module_path = Path(__file__).resolve().parents[1] / "scripts" / "exact_unit_analysis.py"
spec = importlib.util.spec_from_file_location("exact_unit_analysis", module_path)
module = importlib.util.module_from_spec(spec)
spec.loader.exec_module(module)

p, extreme, total = module.exact_signflip([1.0, 1.0])
assert (p, extreme, total) == (0.5, 2, 4)
p, extreme, total = module.exact_signflip([1.0, -1.0])
assert (p, extreme, total) == (1.0, 4, 4)
assert module.holm_adjust([0.01, 0.04, 0.03, 0.2]) == [0.04, 0.09, 0.09, 0.2]
assert module.quantile([0, 1, 2, 3], 0.5) == 1.5
print("PYTHON_UNIT_TESTS=PASS")
