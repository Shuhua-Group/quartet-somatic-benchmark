# pan4somatic interface

Pangenome alignment and somatic calling are outside this repository. Reproduction uses a frozen `pan4somatic` release and supplies its outputs through `config/pan4somatic_outputs.tsv`.

Each row records sample, platform, reference representation, coordinate system, normalized VCF/BAM paths and SHA256 digests, and the exact `pan4somatic` version or commit. All downstream records must be projected to the declared GRCh38 coordinate contract and use canonical chromosome names.

The downstream preflight must verify:

- file and index existence;
- checksums;
- VCF normalization and split biallelic representation;
- BAM quickcheck, coordinate order and read-group/sample identity;
- GRCh38 contig compatibility;
- absence of truth/review membership as a caller input.

The software source is [`Shuhua-Group/pan4somatic`](https://github.com/Shuhua-Group/pan4somatic); the current frozen public source package is [`v1.0.4`](https://github.com/Shuhua-Group/pan4somatic/releases/tag/v1.0.4). Each production input manifest must still record the exact release tag or commit used for that dataset; a repository-wide default must not override run-level provenance. A DOI should be added only after an archived `pan4somatic` release exists and has been independently verified.
