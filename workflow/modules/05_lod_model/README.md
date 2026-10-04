# Formal LOD modelling (v0.1.1)

The primary denominator is the frozen 1,192-allele scoring set. For each
platform-depth cell, detection is modelled against logit canonical VAF using a
binomial-logit model; downsampling seed is a fixed effect and is marginalized
for prediction. Uncertainty uses 1,000 locus-cluster bootstrap replicates.

LOD50/90/95 is reported as non-estimable (`NA`) when fewer than 80% of
bootstrap replicates are valid or when the point estimate is outside the
observed VAF range. `NA` is not zero and is not a detection failure.

Run `bash run.sh test`, `bash run.sh preflight`, then `bash run.sh all` with at
least four cores. Success is
`FORMAL_LOD_RELEASE=PASS_WITH_NONESTIMABLE_TARGETS`. See `README_CN.md`.

