# 09 — Post-freeze evaluation

> Released benchmark: [v1.0](../../README.md), with 1,191 positive SNVs and a 2.141-Gb shared callable region. These pages document construction analyses; user-facing positive-site scoring uses [score_positive.py](../../score_positive.py).

## Scientific question

How well are the released positive alleles recovered in separately generated D5 callsets, and which analyses are affected by read overlap or shared material?

## Inputs

- Manifest of post-freeze D5 VCFs with caller/workflow metadata, material identity, read overlap and participation in negative-space design. RUN02 reuses construction-source HiFi reads and is not read-independent validation.
- Frozen truth registry.
- The released 1,191 positive alleles and callable BED.

## Analysis

The primary endpoint is exact-allele `FILTER=PASS` recovery. Raw exact-record presence is diagnostic. Dedicated audits handle ONT–ClairS format/pileup compatibility and CHM13-to-GRCh38 Strelka2 liftover provenance.

## Code

- Released 1,191-positive scoring: [`score_positive.py`](../../score_positive.py)
- Pre-release callset-analysis provenance: [`analyze_new_d5_callsets.py`](../../workflow/modules/10_independent_validation/scripts/analyze_new_d5_callsets.py)
- ONT–ClairS audit: [`audit_ont_clairs_pileup.py`](../../workflow/modules/10_independent_validation/scripts/audit_ont_clairs_pileup.py)
- CHM13 liftover audit: [`audit_run04_liftover.py`](../../workflow/modules/10_independent_validation/scripts/audit_run04_liftover.py)
- Complete module contract: [`10_independent_validation/README.md`](../../workflow/modules/10_independent_validation/README.md)

## Outputs and manuscript role

Outputs include PASS and raw-presence recovery, stratified recovery, a query-only registry and workflow-specific audit records. The HiFi–DeepSomatic tumour-only result is 1,143/1,191 exact PASS recovery (95.97%), with 1,189/1,191 exact alleles present before PASS filtering.

Query-only calls are not automatically false positives. Without a separately frozen negative-space adjudication, this module does not report biological precision, PPV or F1.

Approximately 500× short-read and 100× HiFi data across four Quartet members and paired workflows provide the 16-BAM construction foundation. RUN02 reuses construction HiFi reads; RUN04 and RUN05 use separate target reads. Existing callset discrepancies informed comparison scope, so these results remain usable for positive-site recovery but do not strictly validate negative scope. Current FP/precision/F1 are NA; see [evaluation scope](../../docs/known_limitations.md).

## Run the released positive-site endpoint

```bash
python3 score_positive.py --truth-vcf release.vcf.gz \
  --query-vcf query.normalized.vcf.gz --output-dir results
```

Download the actual v1.0 VCF from Zenodo and supply its local path as `--truth-vcf`.
