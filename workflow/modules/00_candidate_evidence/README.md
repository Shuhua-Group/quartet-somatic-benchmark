# Candidate nomination and family-aware evidence

This module exposes the read-level evidence engine used upstream of blinded review. It consumes normalized caller outputs, including graph-derived outputs declared through the pan4somatic interface, forms a sensitive exact-allele union, recounts REF/ALT observations in all family/platform/reference datasets and applies the frozen target/family thresholds.

Start from `config/vcf_inputs.template.tsv`, `config/evidence_bams.template.tsv`, and a completed molecular-unit manifest; never commit site-local paths.

Target evidence requires depth ≥100 (NGS) and ≥30 (HiFi), pooled one-sided 99% lower CI ≥5%, VAF ≤30%, and on each independent platform ALT ≥2 with one-sided 95% lower CI ≥1%. Cross-platform VAF difference must be ≤0.10. Linear and graph alignments are paired representations of the same molecules and are not independent votes.

The co-twin and parents are evaluated to label family state; they are not used as an unrecorded veto. The 2% upper-CI boundary denotes strict negative/private power, whereas 5% is the positive benchmark-scope boundary.

This module cannot finalize truth. Its output proceeds to blinded IGV review and then to `03_membership_release`, where final membership is separated from independent callable scoring eligibility. Earlier code that required wet-lab validation as a universal Tier 2 membership rule is not included.
