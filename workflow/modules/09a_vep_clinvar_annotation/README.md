# VEP and ClinVar somatic annotation

This read-only module annotates the frozen 1,613 exact alleles through Ensembl
REST VEP and exact-allele matching to a date- and checksum-frozen ClinVar GRCh38
VCF. Raw VEP JSON, release metadata, ClinVar provenance and all derived tables
are retained. It can also collect pre-existing pangenome-rescued IGV images;
case selection never changes membership or truth tiers.

For final reproduction, set `CLINVAR_VCF` to the archived ClinVar snapshot.
Network download is only a bootstrap convenience and must be frozen before
release. Run `bash run.sh annotate`, `bash run.sh collect-igv`, then
`bash run.sh audit`. See `README_CN.md`.

