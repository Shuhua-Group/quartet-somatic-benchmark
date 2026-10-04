"""Small synthetic regression for the public v1.0 positive-site scorer."""

import gzip
import json
from pathlib import Path
import sys
import tempfile

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from score_positive import main, sha256


def test_positive_endpoint():
    with tempfile.TemporaryDirectory() as tmp:
        root = Path(tmp)
        truth = root / "truth.vcf.gz"
        query = root / "query.vcf"
        header = "##fileformat=VCFv4.3\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n"
        with gzip.open(truth, "wt") as stream:
            stream.write(header)
            for position in range(1, 1192):
                stream.write(f"chr1\t{position}\t.\tA\tC\t.\tPASS\t.\n")
        query.write_text(header +
                         "chr1\t1\t.\tA\tC\t.\tPASS\t.\n" +
                         "chr1\t2\t.\tA\tC\t.\tLowQual\t.\n" +
                         "chr1\t3\t.\tA\tG\t.\tPASS\t.\n" +
                         "chr1\t2000\t.\tA\tT\t.\tPASS\t.\n" +
                         "chrY\t10\t.\tA\tG\t.\tPASS\t.\n")
        output = root / "results"
        main(["--truth-vcf", str(truth), "--query-vcf", str(query),
              "--expected-truth-sha256", sha256(truth), "--output-dir", str(output)])
        metrics = json.loads((output / "metrics.json").read_text())
        assert metrics["TP_exact_PASS"] == 1
        assert metrics["FN_not_exact_PASS"] == 1190
        assert metrics["exact_present_in_supplied_query_VCF"] == 2
        assert metrics["query_only_PASS_unresolved"] == 2
        assert metrics["FP"] is None and metrics["precision"] is None and metrics["F1"] is None


if __name__ == "__main__":
    test_positive_endpoint()
    print("SCORE_POSITIVE_TEST=PASS")
