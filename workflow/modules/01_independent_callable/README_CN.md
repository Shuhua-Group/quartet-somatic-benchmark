# Quartet LCL5 independent somatic callable v0.3.2

本包重建独立的 somatic callable 合同。它不会读取 Quartet germline high-confidence BED、正向 core-diploid BED、IGV 结果、候选位点或 truth membership。

## 冻结的科学定义

1. 正向坐标宇宙：由冻结 GRCh38 FASTA 直接提取 chr1–22、X 的连续 A/C/G/T 区间，BED 为 0-based half-open。
2. 单数据集 callable：`samtools depth -a -d 0 -q 20 -Q 20 -G 0xF04`；NGS depth 100 至该数据集全宇宙均值的 3 倍，HiFi depth 30 至均值的 3 倍。
3. linear family：8 套 linear 数据 callable 的交集；graph family：8 套 CPC1+HPRC1 数据 callable 的交集。
4. `shared = linear ∩ graph`；`pangenome_rescued = graph - linear`；`linear_specific = linear - graph`。
5. SMaHT extreme 与 canonical CNV/LOH exclusion 只作负向扣除。copy-state segmentation 只用于注释和覆盖统计，不作正向入选门槛。

## 上传后运行

```bash
cd /path/to/quartet-analysis
tar -xzf quartet-lcl5-formal-callable-0.3.2.tar.gz
cd quartet-lcl5-formal-callable-0.3.2
chmod 750 run.sh submit_slurm.sh submit_after_preflight.sh progress_report.sh stages/*.sh scripts/*.py slurm/*.sbatch tests/*.sh
bash run.sh test
bash submit_slurm.sh
```

`submit_slurm.sh` 先在当前节点同步执行 fail-closed preflight；只有 reference universe、368 个 BAM 解析、LCL6 read-group 合同和 no-leakage gate 全部通过后才提交任务。随后自动提交：368 个 mean tasks → gather → 368 个 callable tasks → gather → family assembly/release gate。所有 sbatch 文件均未设置 time limit。

## 查看进度

```bash
cd /path/to/quartet-analysis/quartet-lcl5-formal-callable-0.3.2
bash progress_report.sh
```

最终成功标志：

```text
status  INDEPENDENT_SOMATIC_CALLABLE_READY
```

主要输出位于：

```text
LCL5_formal_callable_v0.3.2/04_release_gate/
  LCL5.shared.somatic_callable.GRCh38.bed
  LCL5.pangenome_rescued.somatic_callable.GRCh38.bed
  LCL5.linear_specific.somatic_callable.GRCh38.bed
  region_waterfall.tsv
  copy_state_coverage.tsv
  context_coverage.tsv
  STATUS.tsv
  outputs.sha256
```

该 gate 冻结的是独立 callable 掩膜，不会自动把 reviewed loci 宣称为 final truth；最终 membership integration 必须作为下一个独立、可审计步骤执行。
