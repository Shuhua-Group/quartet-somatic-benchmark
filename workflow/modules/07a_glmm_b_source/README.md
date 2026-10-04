# GLMM B prespecified source fits

This module prepares paired LCL5/LCL6 molecular-unit observations and attempts exactly six prespecified beta-binomial GLMMs: membership and scoring subsets, each with full-default, full-BFGS and variant-only-BFGS fits. It does not add optimizers or silently simplify models after seeing convergence results.

The raw fits are not themselves interpretable results. `07_glmm_b` independently recomputes the convergence/Hessian/numerical gates and runs exact technical-unit sensitivity analyses. Only models passing all gates may be interpreted; non-convergence remains a reported result.
