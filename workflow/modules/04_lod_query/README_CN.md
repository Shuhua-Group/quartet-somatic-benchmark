# Quartet LCL5 LOD query package v0.3.0

本包只完成 LOD 计算准备和 blinded query calling，不执行 truth scoring。

## 合同

- targets：既有 1,613 review loci ±1 kb；预期 1,535 merged intervals。
- NGS：FULL、200×、100×、50×。
- HiFi：FULL、30×、15×。
- seeds：17、29、43；FULL 固定 seed 0 且不下采样。
- chromosomes：chr1–22/X。
- 总任务数：391。
- 仅下采样 LCL5 tumor；parents normal 始终保持全深度。
- HiFi 使用已确认的正式 DeepSomatic 1.8.0 PACBIO paired 模板，并增加 `--regions=target.bed`。
- 所有 query calls 必须完全位于每任务 target BED。

## 安装

```bash
cd /path/to/quartet-analysis
sha256sum -c quartet-lcl5-lod-query-0.3.0.tar.gz.sha256
tar -xzf quartet-lcl5-lod-query-0.3.0.tar.gz
cd quartet-lcl5-lod-query-0.3.0
chmod +x run.sh scripts/*.sh slurm/*.sbatch
bash -n run.sh scripts/*.sh config/*.sh slurm/*.sbatch
command -v samtools bcftools bedtools sbatch
```

先核对 `config/project.env` 的路径和集群工具，再执行：

```bash
./run.sh prepare
wc -l "$OUT_ROOT/lod/lod_tasks.tsv"  # 应为 392，含 header
./run.sh smoke                              # 提交 HiFi 30× seed17 chr22
```

smoke 完成后：

```bash
./run.sh smoke-audit
./run.sh status
```

必须确认 smoke task 的 `completed.txt` 存在、`region_outside_calls=0`、sample 为 LCL5、错误日志为空，再执行：

```bash
./run.sh submit
```

数组任务是 restart-safe 的。已经存在非空 `completed.txt` 的任务会跳过。不要在 final membership/truth freeze 前执行 LOD scoring。
