# Frozen production versions

The manuscript release used samtools 1.23.1, bcftools 1.20, bedtools 2.30.0, R 4.4.3, glmmTMB 1.1.14 and TMB 1.9.19. DeepSomatic query calling used version 1.8.0 in CPU mode. The final release must additionally record the exact container file SHA256; an image tag alone is insufficient.

GATK/Mutect2, Ensembl VEP release 116, ClinVar 2026-08-22 and the final pan4somatic version must be recorded in the release-specific provenance manifest.

The executable GATK distribution and Singularity/Apptainer runtime are site-level
dependencies rather than silently resolved by the Conda environment. LOD
production preflight records their resolved paths and version strings in
`lod/tool_versions.tsv`;
the author-facing release manifest must replace the unresolved GATK and
pan4somatic version fields before a public tag.
