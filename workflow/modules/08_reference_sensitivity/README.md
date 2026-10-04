# Reference-specific sensitivity

This module reports detection sensitivity for the frozen primary scoring set
(1,192 exact alleles) and the linear-specific and pangenome-rescued scoring
extensions (19 and 14 exact alleles). It preserves the separation between core
benchmark performance and reference-representation-dependent extensions.

It consumes frozen membership/scoring registries and exact-allele detection
records. It does not alter callability, membership or truth labels. Run
`bash run.sh test`, then `PROJECT_ROOT=/path/to/project bash run.sh all`.

