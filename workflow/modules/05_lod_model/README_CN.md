# LCL5 formal LOD resolution 0.1.1

本包只修复原 `formal_lod` 因单个高深度层不可识别而全局中止的问题，不改变数据、分母、模型、optimizer、bootstrap次数或80%有效率门槛。

科学合同：

- 主分母固定为1,192个primary scoring exact SNV；
- 每个平台×深度独立拟合 binomial-logit detection vs logit canonical VAF；
- downsample seed为固定效应，并在预测时边际化；
- 1,000次按locus聚类bootstrap，至少4 CPU；
- bootstrap单调有效率低于80%的target输出 `NA`；
- 点估计位于实测VAF范围之外的target输出 `NA`；
- 原始诊断点估计、斜率、有效bootstrap比例和不可估计原因完整保留；
- `NA` 表示当前设计下不可可靠估计，不表示LOD为0，也不表示检测率失败。

运行：

```bash
bash run.sh test
bash run.sh preflight
nohup env PROJECT_ROOT=/path/to/quartet-analysis \
  NCORES=4 LOD_BOOTSTRAPS=1000 \
  bash run.sh all > ../Quartet_formal_LOD_v011_$(date +%Y%m%d_%H%M%S).log 2>&1 &
```

成功标志为 `FORMAL_LOD_RELEASE=PASS_WITH_NONESTIMABLE_TARGETS`，输出路径同时写入 `LCL5_formal_LOD_v0.1.1/latest_output.txt`。
