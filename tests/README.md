# Test scope

`bash tests/run_all.sh` performs private-path/data leakage checks, shell and Python parse checks, candidate-decision boundary regression, exact-allele LOD matrix parse tests, callable no-leakage/resource/family-assembly tests, membership invariants, LOD fixtures, GLMM B numerical helper tests and final annotation classification tests.

The public checkout intentionally lacks controlled production data. Tests requiring the real 1,613-row crosswalk report an explicit fixture skip unless `CROSSWALK` is supplied. Production identity is enforced separately by frozen SHA256 contracts in each release module. GitHub Actions installs the declared candidate-engine dependencies so the decision-boundary regression must pass rather than skip.

The suite also checks that the nine analysis pages are present and that executable analysis code is not duplicated under `analysis/`.
