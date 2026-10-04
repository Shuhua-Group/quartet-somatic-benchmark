# Quartet LCL5 GLMM A 收口包 0.1.1

本包严格执行已经同意的统计方案，不继续试更多优化器：

1. 核对 matched-env `variant_only_BFGS` 与旧冻结系数；
2. 使用 canonical CNV/LOH BED 重写 `copy_state`，复跑 copy-neutral sensitivity；
3. 原样报告两个完整模型的 convergence/Hessian 失败；
4. 将 exact molecular-unit sensitivity 冻结为独立的 unit-level 稳健性证据，明确它不能替代 beta-binomial GLMM。

## 上传与执行

```bash
cd /path/to/quartet-analysis
tar -xzf quartet-lcl5-glmm-a-closeout-0.1.1.tar.gz
cd quartet-lcl5-glmm-a-closeout-0.1.1

nohup bash run.sh all > ../Quartet_GLMM_A_closeout_$(date +%Y%m%d_%H%M%S).log 2>&1 &
echo $!
```

脚本会打印唯一的 `OUTPUT_DIR`，并在其中生成 `completed.txt` 或 `failed.txt`。监控：

```bash
tail -100 ../Quartet_GLMM_A_closeout_*.log
```

完成后打包回传（把下面目录替换成日志中的 `OUTPUT_DIR`）：

```bash
OUT=/path/to/quartet-analysis/results/glmm_a/GLMM_A_closeout_YYYYMMDD_HHMMSS
tar -czf "${OUT}.tar.gz" -C "$(dirname "$OUT")" "$(basename "$OUT")"
sha256sum "${OUT}.tar.gz" > "${OUT}.tar.gz.sha256"
```

## 判定规则

- 两个完整模型维持 `FAIL`：非正定 Hessian；其中 default 还存在 optimizer code 1 / false convergence。
- matched-env variant-only 必须为 `pdHess=TRUE`、optimizer code 0。
- 新旧 variant-only 系数逐 term 比较，阈值为 `max(1e-10, 1e-8 * scale)`。
- copy-neutral 三个预设模型均按原结构复现并进行数值门控；若全部失败，则明确报告为不可估计，不解释系数，也不继续搜索优化器。
- `exact_unit_tests.tsv` 是 molecular-unit 层面的配对/置换证据，与 observation-level beta-binomial GLMM 为互补证据层。

copy-neutral exact molecular-unit 分析在同一冻结的 copy-neutral 子集上重算。任何失败都会写入最终状态表；脚本不会把失败模型隐藏或转换成成功。

0.1.1 将 copy-state 注释改为 `bedtools intersect` 流式查询，避免将约 3,956 万条 copy-neutral intervals 装入 Python 内存。
