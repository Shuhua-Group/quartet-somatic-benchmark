# Quartet LCL5 CNV/LOH 0.1.0

Auditable GRCh38 segmentation for the LCL5 somatic benchmark. The primary model is self-normalized LCL5 depth plus BAF at independently frozen LCL5 high-confidence germline heterozygous SNVs. LCL7/LCL8 depth is recorded only as a technical/accessibility QC layer; biological parents are not treated as a matched normal. Graph and HiFi evidence do not vote independently and are annotated against the resulting GRCh38 BED.

## Required manual configuration

Set `LCL5_GERMLINE_VCF` and `GERMLINE_MARKER_CONFIDENCE_BED` to independently frozen germline heterozygous-marker resources. Do not call new germline markers from the LCL5 somatic BAM for this purpose. The confidence BED limits BAF marker selection only; it must never be reused as the positive somatic callable region.

## Run

```bash
./run.sh 00
MAX_PARALLEL=3 nohup ./launch_array_local.sh 01 > logs/stage01.launch.out 2> logs/stage01.launch.err &
# Wait for Stage 01 to complete and verify 23/23 completion markers.
MAX_PARALLEL=3 nohup ./launch_array_local.sh 02 > logs/stage02.launch.out 2> logs/stage02.launch.err &
# Wait for Stage 02 to complete and verify 23/23 completion markers.
./run.sh 03
./run.sh 04
```

Run Stage 01 and Stage 02 sequentially rather than concurrently because both scan the same large chromosome BAMs. Stage 03 must not run until all 23 completion markers exist for both Stage 01 and Stage 02. Primary release outputs are `04_release_beds/LCL5.copy_state.GRCh38.bed`, `LCL5.core_diploid_confident.GRCh38.bed`, and `LCL5.CNV_LOH_exclusion.GRCh38.bed`.

## Claim boundary

The operational thresholds are pre-release defaults and require sensitivity analysis and visual review before the BED is frozen. Altered regions are excluded from the core diploid BED but may be retained in an extended copy-aware truth tier. Final SNV membership is not used to generate the segmentation.
