# 02 — Callable space and copy state

> Released benchmark: [v1.0](../../README.md), with 1,191 positive SNVs and a 2.141-Gb shared callable region. These pages document construction analyses; user-facing positive-site scoring uses [score_positive.py](../../score_positive.py).

## Scientific question

Where can a somatic allele be scored independently of candidate membership, and which CNV/LOH or extreme regions must be excluded from the primary diploid benchmark?

## Inputs

- Frozen GRCh38 no-alt FASTA.
- Sixteen family/platform/reference BAM datasets.
- Independently frozen LCL5 germline heterozygous markers for BAF segmentation.
- SMaHT extreme intervals and canonical copy-state exclusion rules.

Candidate identity, reviewer decisions and same-family germline benchmark masks are prohibited inputs to callable-space construction.

## Analysis

Per-dataset depth and reference bases define callability; masks are intersected within reference families and partitioned into shared, linear-specific and pangenome-rescued regions. Separately, self-normalized LCL5 depth and BAF define copy-state and CNV/LOH exclusions.

## Source-of-record code

- Reference universe: [`build_reference_universe.py`](../../workflow/modules/01_independent_callable/scripts/build_reference_universe.py)
- Depth-to-callable conversion: [`depth_to_callable.py`](../../workflow/modules/01_independent_callable/scripts/depth_to_callable.py)
- No-leakage audit: [`audit_no_leakage.py`](../../workflow/modules/01_independent_callable/scripts/audit_no_leakage.py)
- CBS segmentation: [`segment_cbs.R`](../../workflow/modules/01a_cnv_loh/scripts/segment_cbs.R)
- Segment integration: [`merge_segments.py`](../../workflow/modules/01a_cnv_loh/scripts/merge_segments.py)
- Module contracts: [`independent callable`](../../workflow/modules/01_independent_callable/README.md), [`CNV/LOH`](../../workflow/modules/01a_cnv_loh/README.md)

## Outputs and manuscript role

Outputs include shared and reference-specific callable BEDs, a copy-state BED, a core diploid BED and an LCL5 CNV/LOH exclusion BED. They define the measurable denominator and explain why positive membership is larger than the primary scoring set.

## Run only this analysis

```bash
bash run.sh callable-test
bash run.sh callable-preflight
bash run.sh cnv-loh-test
bash run.sh cnv-loh-preflight
```

Production callable generation uses the staged cluster launcher described in the module README.
