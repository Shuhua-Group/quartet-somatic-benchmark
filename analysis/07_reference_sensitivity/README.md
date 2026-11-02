# 07 — Paired-reference sensitivity

> Released benchmark: [v1.0](../../README.md), with 1,191 positive SNVs and a 2.141-Gb shared callable region. These pages document construction analyses; user-facing positive-site scoring uses [score_positive.py](../../score_positive.py).

## Scientific question

When the same short-read or HiFi molecules are processed through GRCh38 and CPC1+HPRC1 workflows, which VAF measurements change and which alleles change formal scoring eligibility?

## Inputs

- Frozen primary and extension scoring registries.
- Exact-allele detection records.
- The 54,712-locus family recount table.
- The independently defined 2,115-locus paired analytical cohort.

## Analysis

One analysis reports matched release-layer sensitivity for the primary and reference-specific scoring sets. A second directly compares pooled LCL5 VAF measurements between paired reference workflows and classifies a material descriptive change as an absolute shift of at least one percentage point.

## Source-of-record code

- Release-layer sensitivity: [`reference_sensitivity.py`](../../workflow/modules/08_reference_sensitivity/scripts/reference_sensitivity.py)
- Paired VAF/eligibility audit: [`analyze_reference_change.py`](../../workflow/modules/08a_paired_reference_change/scripts/analyze_reference_change.py)
- Module contracts: [`reference sensitivity`](../../workflow/modules/08_reference_sensitivity/README.md), [`paired-reference change`](../../workflow/modules/08a_paired_reference_change/README.md)

## Outputs and manuscript role

Within 2,115 analytical loci, 216 short-read and 123 HiFi loci changed by at least 1 percentage point; 35 changed formal eligibility (27 GRCh38-eligible only, 8 CPC1+HPRC1-eligible only). These are reference-associated workflow effects, not raw PASS-set differences and not evidence that one reference is universally superior.

## Run only this analysis

```bash
bash run.sh reference-change-test
bash run.sh reference-sensitivity
bash run.sh reference-change
```
