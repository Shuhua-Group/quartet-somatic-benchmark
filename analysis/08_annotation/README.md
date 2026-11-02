# 08 — Functional and ClinVar annotation

> Released benchmark: [v1.0](../../README.md), with 1,191 positive SNVs and a 2.141-Gb shared callable region. These pages document construction analyses; user-facing positive-site scoring uses [score_positive.py](../../score_positive.py).

## Scientific question

What versioned functional and exact-allele ClinVar annotations belong to the frozen benchmark alleles, and how are they distributed across release strata?

## Inputs

- Frozen 1,613 exact alleles.
- Versioned Ensembl REST VEP responses.
- Date- and checksum-frozen ClinVar GRCh38 VCF.
- Final membership and scoring registries.

## Analysis

The resource module prepares VEP inputs, preserves raw responses and performs exact-allele ClinVar matching. The final module joins those annotations to release classes and produces descriptive source-data tables. Annotation is read-only with respect to review, membership, callability and scoring.

## Source-of-record code

- VEP annotation: [`annotate_vep_rest.py`](../../workflow/modules/09a_vep_clinvar_annotation/scripts/annotate_vep_rest.py)
- Exact ClinVar join: [`merge_clinvar_somatic.py`](../../workflow/modules/09a_vep_clinvar_annotation/scripts/merge_clinvar_somatic.py)
- Resource finalization: [`finalize_local_results.py`](../../workflow/modules/09a_vep_clinvar_annotation/scripts/finalize_local_results.py)
- Release-layer join: [`build_final_annotation.py`](../../workflow/modules/09_annotation/scripts/build_final_annotation.py)
- Module contracts: [`VEP/ClinVar resource`](../../workflow/modules/09a_vep_clinvar_annotation/README.md), [`final annotation`](../../workflow/modules/09_annotation/README.md)

## Outputs and manuscript role

Outputs include raw/provenance-frozen annotation resources, exact-allele ClinVar status, consequence summaries and membership-stratified source data. `NO_RECORD` is not interpreted as benignity.

## Run only this analysis

```bash
bash run.sh annotation-test
bash run.sh annotation
```
