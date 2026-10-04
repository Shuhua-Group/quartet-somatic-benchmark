# LCL5 GLMM B resolution 0.1.0

本包将GLMM B的数值失败及其替代性technical-unit稳健性分析正式冻结。它不会重新拟合GLMM、增加optimizer或改变truth membership。

主要输出：

- 六个RDS的修正数值门控；
- 1,192个scoring variants、29个technical molecular units的graph/linear配对表；主estimand与既有GLMM A unit sensitivity一致，为unit内位点VAF差的均值；pooled-count VAF差仅作描述性敏感性列；
- 四个预设target×platform层的双侧完全枚举sign-flip检验；
- 10,000次unit-resample percentile bootstrap区间；
- 四项Holm校正；
- 输入、结果、环境和release checksum。

推断边界：molecular unit是技术单元，不是独立生物学样本。本分析只支持graph/linear计数稳定性，不支持人群或生物学重复层面的因果推断。

运行：

```bash
bash run.sh test
bash run.sh preflight
STAMP=$(date +%Y%m%d_%H%M%S)
nohup env PROJECT_ROOT=/path/to/quartet-analysis \
  STAMP="$STAMP" NCORES=4 UNIT_BOOTSTRAPS=10000 \
  bash run.sh all > ../Quartet_GLMM_B_resolution_${STAMP}.log 2>&1 &
```

成功标志：`GLMM_B_RESOLUTION_RELEASE=PASS`。
