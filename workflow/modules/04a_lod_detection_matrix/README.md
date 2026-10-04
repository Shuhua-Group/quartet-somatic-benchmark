# Exact-allele LOD detection matrix

This module verifies all 391 query-task contracts and constructs the unlabeled 1,613-locus × 17-design-cell exact-allele detection matrix (27,421 rows). Detection requires an exact `CHROM/POS/REF/ALT` match and `FILTER=PASS`. It consumes no IGV, truth-tier, membership or scoring labels; the downstream LOD model performs the frozen 1,192-locus denominator restriction.

Every query VCF, index, task contract and task checksum is verified before a row enters the matrix. `NOT_RECORDED` is distinct from a filtered exact record. The module does not call an unlabeled candidate detection fraction sensitivity.

Set `LOD_SITES`, `LOD_TASKS`, `LOD_QUERY_ROOT` and `LOD_MATRIX_OUT`, then run `bash run.sh all`.
