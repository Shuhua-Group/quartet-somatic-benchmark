# 06 — Statistical-model robustness

> Released benchmark: [v1.0](../../README.md), with 1,191 positive SNVs and a 2.141-Gb shared callable region. These pages document construction analyses; user-facing positive-site scoring uses [score_positive.py](../../score_positive.py).

## Scientific question

Are the prespecified platform/reference effects numerically interpretable, stable in copy-neutral regions and consistent across technical molecular units?

## Inputs

- Frozen observation-level LCL5/LCL6 evidence.
- Copy-state annotation.
- The pre-release 1,192-site modelling input and 29 technical molecular units; the published positive VCF has 1,191 alleles.
- Prespecified GLMM A and six GLMM B fits.

## Analysis

GLMM A audits convergence, Hessian, coefficient and copy-neutral sensitivity without optimizer search. GLMM B source code fits exactly the declared models; the audit module independently recomputes numerical gates. When likelihood models are invalid, exact two-sided sign-flip tests and unit-resample intervals are reported as sensitivity analyses rather than biological-replicate inference.

## Source-of-record code

- GLMM A fit/audit: [`run_main_glmm_a.R`](../../workflow/modules/06_glmm_a/scripts/run_main_glmm_a.R), [`audit_main_glmm_a.R`](../../workflow/modules/06_glmm_a/scripts/audit_main_glmm_a.R)
- Copy-neutral analysis: [`copy_neutral_glmm.R`](../../workflow/modules/06_glmm_a/scripts/copy_neutral_glmm.R)
- Exact-unit sensitivity: [`exact_unit_sensitivity.py`](../../workflow/modules/06_glmm_a/scripts/exact_unit_sensitivity.py)
- GLMM B preparation/fit: [`prepare_glmm_b.py`](../../workflow/modules/07a_glmm_b_source/scripts/prepare_glmm_b.py), [`run_glmm_b.R`](../../workflow/modules/07a_glmm_b_source/scripts/run_glmm_b.R)
- GLMM B numerical audit: [`audit_glmm_b.R`](../../workflow/modules/07_glmm_b/scripts/audit_glmm_b.R)
- GLMM B exact-unit analysis: [`exact_unit_analysis.py`](../../workflow/modules/07_glmm_b/scripts/exact_unit_analysis.py)
- Module contracts: [`GLMM A`](../../workflow/modules/06_glmm_a/README.md), [`GLMM B source`](../../workflow/modules/07a_glmm_b_source/README.md), [`GLMM B audit`](../../workflow/modules/07_glmm_b/README.md)

## Outputs and manuscript role

The outputs expose valid and failed fits, coefficient comparisons, copy-neutral sensitivity, exact-unit contrasts, bootstrap intervals and Holm-adjusted tests. Failed models remain failed and are not silently simplified.

## Run only this analysis

```bash
bash run.sh glmm-a-test
bash run.sh glmm-b-source-test
bash run.sh glmm-b-test
# Production, after site configuration:
bash run.sh glmm-a
bash run.sh glmm-b-source
bash run.sh glmm-b
```
