#!/usr/bin/env bash
set -Eeuo pipefail
PKG=$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)
python3 -m py_compile "$PKG/scripts/build_final_annotation.py"
PKG="$PKG" python3 - <<'PY'
import importlib.util
import os
from pathlib import Path
p=Path(os.environ['PKG'])/'scripts/build_final_annotation.py'
spec=importlib.util.spec_from_file_location('m',p);m=importlib.util.module_from_spec(spec);spec.loader.exec_module(m)
assert m.functional_priority({'vep_most_severe_consequence':'missense_variant','vep_transcript_consequences':''})
assert m.functional_priority({'vep_most_severe_consequence':'intron_variant','vep_transcript_consequences':'splice_acceptor_variant,intron_variant'})
assert not m.functional_priority({'vep_most_severe_consequence':'intron_variant','vep_transcript_consequences':'intron_variant'})
print('TEST_FUNCTIONAL_CLASSIFICATION=PASS')
PY
echo "PACKAGE_TESTS=PASS"
