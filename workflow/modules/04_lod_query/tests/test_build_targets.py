#!/usr/bin/env python3
import subprocess
import tempfile
from pathlib import Path


ROOT = Path(__file__).resolve().parents[1]


with tempfile.TemporaryDirectory() as temp_dir:
    temp = Path(temp_dir)
    fai = temp / "ref.fa.fai"
    sites = temp / "sites.tsv"
    bed = temp / "targets.bed"
    normalized = temp / "targets.bed.sites.tsv"
    fai.write_text(
        "".join(f"chr{i}\t{1000 if i == 1 else 500}\t0\t0\t0\n" for i in range(1, 23))
        + "chrX\t500\t0\t0\t0\n",
        encoding="utf-8",
    )
    sites.write_text(
        "variant_id\tchrom\tpos\tref\talt\n"
        "chr1:1:A:C\tchr1\t1\tA\tC\n"
        "chr1:20:G:T\tchr1\t20\tG\tT\n"
        "chr2:500:C:A\tchr2\t500\tC\tA\n",
        encoding="utf-8",
    )
    subprocess.run(
        [
            "python3", str(ROOT / "scripts/build_targets.py"),
            "--sites", str(sites), "--fai", str(fai), "--padding", "10",
            "--expected-sites", "3", "--expected-intervals", "2",
            "--output-bed", str(bed), "--output-sites", str(normalized),
        ],
        check=True,
    )
    assert bed.read_text(encoding="utf-8") == "chr1\t0\t30\nchr2\t489\t500\n"
    assert len(normalized.read_text(encoding="utf-8").splitlines()) == 4

print("LOD_TARGET_BUILD_TEST=PASS")
