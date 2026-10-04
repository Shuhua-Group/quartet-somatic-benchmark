# Independent somatic callable regions (v0.3.2)

This module derives callable regions directly from the frozen GRCh38 FASTA and
16 BAM datasets. It does not consume a same-family germline high-confidence
mask, candidate/review membership, or a positive copy-neutral mask.

Per-dataset depth uses MAPQ >=20, base quality >=20 and excludes flag mask
`0xF04`. NGS and HiFi lower depth thresholds are 100 and 30, respectively; the
upper bound is three times that dataset's genome-wide mean. Eight linear and
eight graph callability masks are intersected within reference family, then
partitioned into shared, pangenome-rescued and linear-specific regions. SMaHT
extreme and canonical CNV/LOH intervals are negative exclusions; copy state is
annotation only.

Run `bash run.sh test`, then `bash submit_slurm.sh`. The staged 368-task chain
ends only when `04_release_gate/STATUS.tsv` reports
`INDEPENDENT_SOMATIC_CALLABLE_READY`. See `README_CN.md` for cluster commands.

