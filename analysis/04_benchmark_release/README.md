# 04 — Benchmark membership and scoring release

> Released benchmark: [v1.0](../../README.md), with 1,191 positive SNVs and a 2.141-Gb shared callable region. These pages document construction analyses; user-facing positive-site scoring uses [score_positive.py](../../score_positive.py).

## Scientific question

What is the released positive denominator, and how is evidence strength represented?

## Inputs

- Locked post-review dispositions.
- Independent shared and reference-specific callable BEDs.
- CNV/LOH and SMaHT extreme exclusions.
- Frozen family-state corrections.

## Analysis

The integration assigns exact alleles to primary, linear-specific or pangenome-rescued membership and independently evaluates whether their REF spans lie inside the matching callable region. It writes normalized VCFs and BEDs without overwriting previous output directories.

## Source-of-record code

- Membership/scoring registry: [`build_registry.py`](../../workflow/modules/03_membership_release/scripts/build_registry.py)
- Integration driver: [`run_integration.sh`](../../workflow/modules/03_membership_release/scripts/run_integration.sh)
- VCF writer: [`write_vcf.py`](../../workflow/modules/03_membership_release/scripts/write_vcf.py)
- Complete module contract: [`03_membership_release/README.md`](../../workflow/modules/03_membership_release/README.md)

## Current output and manuscript role

- Current positive scoring benchmark: 1,191 SNVs.
- `CORE`: 1,126 SNVs.
- `CURATED_FAMILY_RESOLVED`: 65 SNVs.
- Reference-specific observations remain a separate analytical resource and are not pooled into the 1,191 denominator.

Pre-release reconciliation excluded `chr1:205736849:T:C` owing to graph-lane target-platform discordance. The Zenodo VCF contains the resulting 1,191 alleles. Intermediate construction counts are not additional released benchmark versions.

## Run only this analysis

```bash
bash run.sh membership-test
bash run.sh membership
```
