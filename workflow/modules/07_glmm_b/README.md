# GLMM B numerical resolution (v0.1.0)

This module freezes corrected numerical gates for all six prespecified GLMM B
fits and performs the predeclared technical-unit sensitivity analysis. It does
not refit models, add optimizers, or change truth membership.

The unit analysis uses 1,192 scoring variants and 29 technical molecular units,
with exact two-sided sign-flip tests, 10,000 unit-resample percentile bootstrap
intervals and Holm correction across four target-by-platform contrasts.
Technical units are not independent biological replicates; inference is
restricted to graph/linear count stability.

Run `bash run.sh test`, `bash run.sh preflight`, then `bash run.sh all` with at
least four cores. Success requires `GLMM_B_RESOLUTION_RELEASE=PASS`.

