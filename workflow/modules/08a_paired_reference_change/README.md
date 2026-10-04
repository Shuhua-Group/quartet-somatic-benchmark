# Paired-reference VAF-change audit

This module compares pooled LCL5 read-level VAF measurements obtained from the
same short-read and HiFi molecules under GRCh38 and CPC1+HPRC1 workflows. It
reproduces the frozen 54,712-locus recount and the independently defined
2,115-locus analytical cohort. A material descriptive change is an absolute
VAF shift of at least one percentage point.

The analysis reports 216 materially changed analytical loci in short reads,
123 in HiFi and 35 formal eligibility changes (27 GRCh38-eligible only and
8 CPC1+HPRC1-eligible only). These are reference-associated workflow effects,
not raw FILTER=PASS VCF set differences and not proof that either reference is
universally more accurate.

Run `bash run.sh test` for source validation. Production execution requires the
frozen 54,712-locus recount table and 2,115-locus analytical cohort.
