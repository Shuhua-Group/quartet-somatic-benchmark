# GLMM A closeout (v0.1.1)

This module closes the prespecified beta-binomial analysis without optimizer
search. It independently audits the matched-environment RDS fits, compares the
valid variant-only coefficients with the earlier freeze, reannotates canonical
copy state, and runs copy-neutral and exact molecular-unit sensitivity analyses.

Interpretable fits must have optimizer code 0, positive-definite Hessian,
finite fixed effects, strictly positive finite standard errors, finite
variance-covariance entries and a finite valid log-likelihood. Failed full or
copy-neutral models remain reported as failed; coefficients from failed models
are not interpreted. Exact unit tests are complementary and do not replace the
observation-level GLMM.

Run `bash run.sh test` and `bash run.sh all` in the matched R environment. See
`README_CN.md` for the output contract.

