# Independent callset analysis

This module retains the code and checks for the separately generated D5 callsets. Its historical input registry predates final positive-set reconciliation and must not be used as the v1.0 scoring denominator. For the released 1,191 alleles, use the [Zenodo VCF](https://doi.org/10.5281/zenodo.23131138) and the root-level [positive-site scorer](../../../score_positive.py).

The analyses distinguish exact FILTER=PASS recovery from exact presence in a VCF that retains filtered records. Query-only calls are discrepancies, not automatically false positives. The ONT–ClairS compatibility and CHM13-to-GRCh38 liftover audits are diagnostic and do not modify benchmark membership or the comparison BED.

To reproduce the archived analysis, supply the original input manifests and run `bash run.sh test` before `bash run.sh all`. Preserve the original dataset, material and workflow provenance when interpreting outputs; do not relabel pre-release intermediate counts as the published v1.0 contract.
