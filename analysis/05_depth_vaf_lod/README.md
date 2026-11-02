# 05 — Depth–VAF detection and LOD

> Released benchmark: [v1.0](../../README.md), with 1,191 positive SNVs and a 2.141-Gb shared callable region. These pages document construction analyses; user-facing positive-site scoring uses [score_positive.py](../../score_positive.py).

## Scientific question

Across short-read and HiFi data, how does exact positive-site detection change with depth and VAF, and for which cells can LOD50/90/95 be estimated without extrapolation?

## Inputs

- Frozen 1,613-locus target design.
- NGS FULL/200×/100×/50× and HiFi FULL/30×/15× query callsets across prespecified seeds.
- Pre-release 1,192-allele modelling registry; the published positive VCF has 1,191 alleles.

Truth labels are not consumed during query calling or detection-matrix construction.

## Analysis

The workflow creates 391 tasks, verifies every VCF/index/task contract, records exact `CHROM:POS:REF:ALT` PASS detection in a 1,613 × 17 matrix, and then fits prespecified binomial-logit detection models. LOD targets outside observed VAF support or with <80% valid bootstrap replicates remain `NA`.

## Source-of-record code

- Target/task construction: [`build_targets.py`](../../workflow/modules/04_lod_query/scripts/build_targets.py)
- Query execution: [`02_query_task.sh`](../../workflow/modules/04_lod_query/scripts/02_query_task.sh)
- Detection matrix: [`build_lod_detection_matrix.py`](../../workflow/modules/04a_lod_detection_matrix/scripts/build_lod_detection_matrix.py)
- Model data preparation: [`prepare_lod.py`](../../workflow/modules/05_lod_model/scripts/prepare_lod.py)
- LOD fit/bootstrap/gates: [`fit_lod_resolution.R`](../../workflow/modules/05_lod_model/scripts/fit_lod_resolution.R)
- Module contracts: [`query`](../../workflow/modules/04_lod_query/README.md), [`matrix`](../../workflow/modules/04a_lod_detection_matrix/README.md), [`model`](../../workflow/modules/05_lod_model/README.md)

## Outputs and manuscript role

Outputs are the task manifest, exact-allele detection matrix, fitted detection curves, bootstrap validity records and gated LOD50/90/95 table. This supports the depth–VAF measurement-boundary result; `NA` is never recoded as zero.

## Run only this analysis

```bash
bash run.sh lod-query-test
bash run.sh lod-matrix-test
bash run.sh lod-model-test
# Production, after site configuration:
bash run.sh lod-matrix
bash run.sh lod-model
```
