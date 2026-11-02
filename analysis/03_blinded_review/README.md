# 03 — Blinded IGV review

> Released benchmark: [v1.0](../../README.md), with 1,191 positive SNVs and a 2.141-Gb shared callable region. These pages document construction analyses; user-facing positive-site scoring uses [score_positive.py](../../score_positive.py).

## Scientific question

How were 1,613 candidate loci visually reviewed without provisional-label leakage, and how were two independent reviews reconciled?

## Inputs

- Frozen 1,613-locus review queue.
- Exactly 16 local tracks per locus: four family members × two platforms × two reference representations.
- Two locked reviewer exports and a prespecified nine-locus adjudication table.

## Analysis

The preparation module freezes tracks, creates blinded batches and renders restart-safe screenshots. The integration module verifies locus identity and reviewer independence, compares decisions and applies only the locked adjudication records.

## Source-of-record code

- Track freeze: [`freeze_tracks.py`](../../workflow/modules/02a_igv_review_preparation/scripts/freeze_tracks.py)
- Batch and command generation: [`build_igv_batches.py`](../../workflow/modules/02a_igv_review_preparation/scripts/build_igv_batches.py)
- Dual-review comparison: [`00_build_dual_review_comparison.py`](../../workflow/modules/02_review_integration/scripts/00_build_dual_review_comparison.py)
- Post-review membership: [`01_build_postmanual_membership.py`](../../workflow/modules/02_review_integration/scripts/01_build_postmanual_membership.py)
- Module contracts: [`IGV preparation`](../../workflow/modules/02a_igv_review_preparation/README.md), [`review integration`](../../workflow/modules/02_review_integration/README.md)

## Outputs and manuscript role

The frozen review result contains 1,595 `IGV_PASS`, 17 `IGV_HOLD_UNCERTAIN` and one `IGV_REJECT_ARTIFACT` allele. These records support positive membership but still do not define scoring eligibility.

## Run only this analysis

```bash
bash run.sh igv-review-prepare
bash run.sh review-compare
bash run.sh review
```
