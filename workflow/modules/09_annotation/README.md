# Final membership-stratified annotation

This module joins the frozen 1,613-allele VEP/ClinVar result to final membership
and scoring classes. It regenerates descriptive functional tables, prioritized
allele lists and Source Data for the 1,595 positive
membership alleles and the 1,192/19/14 scoring strata.

Functional-priority consequences are predefined (missense, stop gained/lost,
start lost, canonical splice donor/acceptor). Annotation cannot change IGV,
membership, callability or scoring eligibility. ClinVar `NO_RECORD` is neither
benign nor evidence of absent somatic/oncogenic relevance. No inferential P
values are assigned to deterministic release classes.

Figure-rendering code is intentionally not included in the v1.0.0 repository.

Run `bash run.sh test`, `bash run.sh preflight`, then `bash run.sh all`.
