# LOD query calling (v0.3.0)

This module builds the exact 1,613-locus +/-1 kb target design and performs
blinded query calling; it never consumes truth labels for scoring. The expected
design is 1,535 merged intervals and 391 tasks: NGS FULL/200x/100x/50x and HiFi
FULL/30x/15x, with seeds 17/29/43 for downsampling and seed 0 for FULL.

Only the LCL5 tumor is downsampled; the parental normal remains full depth.
NGS uses the frozen GATK paired-sample contract and HiFi uses the frozen
DeepSomatic 1.8.0 PACBIO paired contract with target-region confinement.
The frozen output-header signatures are `LCL5,Parents` for NGS Mutect2 and
`LCL5` for HiFi DeepSomatic. Required host directories are explicitly bound
into Singularity so output and intermediate directories remain writable.

Run `bash run.sh test`, `bash run.sh prepare`, and the HiFi smoke gate before
`bash run.sh submit`. Every task must have exact sample, achieved-depth,
region-confinement, index and checksum contracts. See `README_CN.md`.
