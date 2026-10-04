# Input inventory

Public code does not bundle large or controlled data. Each production release must provide a tab-separated input manifest with: logical name, role, path or persistent identifier, bytes, SHA256, genome build, access status and producing software/version.

Start from `config/release_input_manifest.tsv.example`. Local paths are execution metadata and must not replace persistent identifiers in the archived/public manifest.

Required input classes:

1. GRCh38 no-alt FASTA, FAI and dictionary.
2. Sixteen coordinate-sorted/indexed BAMs described by `config/datasets.tsv`.
3. Canonical CNV/LOH exclusion, copy-state and SMaHT context BEDs.
4. Frozen candidate/evidence table; two locked blinded-review TSV exports in
   `schemas/reviewer_decisions.header.tsv` format; the internal-only IGV
   provenance key; and adjudication. Original workbooks are archived unchanged
   outside Git and their SHA256 values belong in the release input manifest.
5. `pan4somatic` normalized output manifest for graph-derived evidence; see `pan4somatic_interface.md`.
6. The 391 query VCFs or their checksum-verified detection matrix.
7. Canonical VAF/count table for LOD and GLMM analyses.
8. Frozen VEP/ClinVar exact-allele annotation table.
9. Optional independent caller VCFs, only after their independence metadata are approved.

Do not deliver the internal evidence key to reviewers before both reviews lock.
Do not commit credentials, human-identifying metadata, absolute private paths
or raw reviewer workbooks.
