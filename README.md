# Chinese Quartet LCL5 subclonal SNV benchmark v1.0

A pangenome-informed, family-resolved benchmark of **1,191 biallelic positive SNVs** (1,126 Core; 65 Curated family-resolved) in GRCh38 coordinates. The paired comparison BED spans **2,057,510,287 bp** on chromosomes 1–22 and X. This material-specific resource does not establish when individual alleles arose.

![Quartet benchmark overview](docs/assets/quartet_analysis_overview.svg)

## Download

Get the benchmark from the [Zenodo v1.0 record](https://zenodo.org/records/23131138) (DOI: 10.5281/zenodo.23131138). Open its **Files** section to download the individual files; no multi-part archive is needed.

| File | Purpose |
| --- | --- |
| Positive SNV VCF | The 1,191 exact positive alleles |
| VCF index | Tabix index for the VCF |
| Comparison BED | Region in which the benchmark is intended to be compared |
| [Original 16-track IGV snapshots](https://zenodo.org/records/23131138/files/Chinese_Quartet_LCL5_original_IGV_1191_v1.0.zip?download=1) | Original images for all 1,191 benchmark-positive SNVs in a single ZIP (`Chinese_Quartet_LCL5_original_IGV_1191_v1.0.zip`) |
| Recommended DNA manifest | Source FASTQ links and MD5 checksums for the recommended 2016 LCL5 and pooled-parent material |
| Release README | File descriptions and benchmark scope |
| SHA-256 checksums | Integrity check for the six data and documentation files |

Download the six files listed in `SHA256SUMS.txt`, together with `SHA256SUMS.txt`, into one directory and run `shasum -a 256 -c SHA256SUMS.txt` there. The [machine-readable release contract](release/CONTRACT.json) records the expected filenames, checksums and scientific scope.

## Evaluate a somatic callset

Represent query calls on GRCh38, split multiallelic records and normalize against the matching reference FASTA. Preserve the original FILTER values: `.` is not PASS. An exact `CHROM:POS:REF:ALT` somatic FILTER=PASS match to the VCF is a recovered positive, regardless of the query VAF; an unmatched positive is not recovered.

We recommend [`som.py` from the hap.py suite](https://github.com/Illumina/hap.py/blob/master/doc/sompy.md) as a standard-engine check of positive-site recovery. Supply a normalized, biallelic, somatic PASS-SNV query VCF with matching GRCh38 contig names:

```bash
som.py Chinese_Quartet_LCL5_somatic_benchmark_v1.0_GRCh38_HPRC1CPC1.snv.vcf.gz \
  query.somatic.PASS.normalized.vcf.gz \
  --count-unk --no-fixchr-truth --no-fixchr-query \
  -r GRCh38.fa -o quartet_sompy
```

In the `SNVs` row of `quartet_sompy.stats.csv`, use `tp`, `fn` and `recall` for positive-site recovery. We cross-checked these counts in 11 complete callsets with `som.py` 0.3.10. With no validated FP region supplied, `unk` is unclassified query-only output; **do not interpret the generated `fp` or `precision` fields as Quartet performance or calculate F1 from them**. The repository's [positive-site scorer](score_positive.py) additionally reports per-site status and query-only counts:

```bash
python3 score_positive.py \
  --truth-vcf Chinese_Quartet_LCL5_somatic_benchmark_v1.0_GRCh38_HPRC1CPC1.snv.vcf.gz \
  --query-vcf query.normalized.vcf.gz \
  --output-dir results
```

Both tools check positives; neither makes the released BED an exhaustive allele-level negative set. Query-only calls require separate interpretation. See [scientific contract](docs/analysis_contract.md) and [limitations](docs/known_limitations.md).

## Reproducibility and citation

[Construction and analysis modules](analysis/) · [Review provenance](source_data/) · [Input inventory](docs/inputs.md) · [Data availability](docs/data_availability.md) · [Recommended DNA manifest on Zenodo](https://zenodo.org/records/23131138)

This repository contains analysis code and the repository-specific overview only; manuscript main and supplementary figures are not distributed here. The Zenodo VCF and BED are the release files of record.

Tang, Xia. *Pangenome-informed, family-resolved subclonal SNV benchmark for Chinese Quartet LCL5*, v1.0. Zenodo. [doi:10.5281/zenodo.23131138](https://doi.org/10.5281/zenodo.23131138). Data: CC BY 4.0; code: BSD 3-Clause. Upstream alignment and calling: [pan4somatic](https://github.com/Shuhua-Group/pan4somatic).

Correspondence: Prof. Shuhua Xu ([xushua@fudan.edu.cn](mailto:xushua@fudan.edu.cn)). Technical questions: Dr. Xia Tang ([tang.xia@fudan.edu.cn](mailto:tang.xia@fudan.edu.cn)).
