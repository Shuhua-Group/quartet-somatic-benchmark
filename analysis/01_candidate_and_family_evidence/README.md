# 01 — Candidate and family evidence

> Released benchmark: [v1.0](../../README.md), with 1,191 positive SNVs and a 2.141-Gb shared callable region. These pages document construction analyses; user-facing positive-site scoring uses [score_positive.py](../../score_positive.py).

## Scientific question

Which exact SNV alleles have reproducible evidence in LCL5, and how do the co-twin and parents constrain their family state before blinded review?

## Inputs

- Normalized caller outputs declared through the frozen VCF manifest.
- LCL5, LCL6, LCL7 and LCL8 BAMs for short-read/HiFi and GRCh38/CPC1+HPRC1 representations.
- Technical molecular-unit manifest.
- Frozen threshold contract; reference representations of the same molecules are paired measurements, not independent votes.

## Analysis

The workflow builds a sensitive exact-allele union, recounts REF/ALT observations, aggregates technical evidence and applies target/family rules. It records the 54,712-locus evidence universe but cannot assign final truth membership.

## Source-of-record code

- Candidate union: [`collect_candidates.py`](../../workflow/modules/00_candidate_evidence/scripts/collect_candidates.py)
- Read evidence: [`count_evidence.py`](../../workflow/modules/00_candidate_evidence/scripts/count_evidence.py)
- Technical-unit evidence: [`count_technical_unit_evidence.py`](../../workflow/modules/00_candidate_evidence/scripts/count_technical_unit_evidence.py)
- Lane decisions: [`build_lane_decisions.py`](../../workflow/modules/00_candidate_evidence/scripts/build_lane_decisions.py)
- Final pre-review classification: [`classify_candidates.py`](../../workflow/modules/00_candidate_evidence/scripts/classify_candidates.py)
- Threshold sensitivity: [`threshold_sensitivity.py`](../../workflow/modules/00_candidate_evidence/scripts/threshold_sensitivity.py)
- Complete module contract: [`00_candidate_evidence/README.md`](../../workflow/modules/00_candidate_evidence/README.md)

## Outputs and manuscript role

The output is an auditable candidate/evidence table with platform, reference-lane, technical-unit and family-state fields. It supports the benchmark-construction and family-evidence sections; it does not by itself define the 1,595 positive alleles.

## Run only this analysis

```bash
bash run.sh candidate-test
bash workflow/modules/00_candidate_evidence/run.sh all
```

Populate the module's example manifests with site-local paths before production execution.
