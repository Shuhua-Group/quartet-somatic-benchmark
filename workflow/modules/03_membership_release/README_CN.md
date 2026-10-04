# Quartet LCL5 final membership integration 0.1.1

本包执行 callable v0.3.2 之后的确定性最终整合，不重跑 IGV、family gate、LOD query calling、GLMM A 或 VEP。

## 冻结科学合同

- 1,613 条审核宇宙：1,595 PASS、17 HOLD、1 artifact。
- 1,595 PASS 分为：1,460 reference-robust、98 family-resolved private、21 linear-specific、16 pangenome-rescued。
- 主评分：1,558 个架构中立 membership 中，exact REF span 位于 shared callable 的子集。
- linear-specific 扩展：21 个 membership 中位于 linear-family callable（shared ∪ linear-specific）的子集。
- pangenome-rescued 扩展：16 个 membership 中位于 graph-family callable（shared ∪ rescued）的子集。
- 17 HOLD 不进入正 truth，且从 benchmark BED 扣除。
- 1 个已确认 artifact 不进入正 truth；它是已确认负位点，不因“artifact”标签自动从 benchmark BED 扣除。
- CNV/LOH 与 SMaHT extreme 为 callable v0.3.2 已冻结的负向排除；copy state 仅注释，不作正向门槛。
- membership VCF 与 scoring VCF/BED 物理分离，禁止把区域交集数误写为全部 truth membership 数。

## 运行

在服务器项目根目录解压后：

```bash
ROOT=/path/to/quartet-analysis
cd "$ROOT"
sha256sum -c quartet-lcl5-final-membership-integration-0.1.1.tar.gz.sha256
tar -xzf quartet-lcl5-final-membership-integration-0.1.1.tar.gz
cd quartet-lcl5-final-membership-integration-0.1.1
bash run.sh test

STAMP=$(date +%Y%m%d_%H%M%S)
LOG="$ROOT/Quartet_final_membership_integration_launcher_${STAMP}.log"
PID_FILE="$ROOT/Quartet_final_membership_integration.latest.pid"

nohup env PROJECT_ROOT="$ROOT" STAMP="$STAMP" bash run.sh all > "$LOG" 2>&1 &
PID=$!
echo "$PID" > "$PID_FILE"
echo "PID=$PID"
echo "LOG=$LOG"
echo "PID_FILE=$PID_FILE"
```

该步骤主要扫描大 BED 并生成最终 benchmark BED，必须后台运行。包内固定同时执行四个相互独立的 exact-span 区域查询；每个 bedtools 流本身是单线程，因此总速度仍会受共享存储 I/O 限制。

## 查看

```bash
ROOT=/path/to/quartet-analysis
PID=$(cat "$ROOT/Quartet_final_membership_integration.latest.pid")
LOG=$(ls -1t "$ROOT"/Quartet_final_membership_integration_launcher_*.log | head -1)
ps -p "$PID" -o pid,etime,stat,pcpu,pmem,args || echo PROCESS_FINISHED
tail -100 "$LOG"
```

成功标志为 `FINAL_MEMBERSHIP_INTEGRATION=PASS`。返回生成的 `Quartet_final_membership_integration_*.txt`，以及输出目录中 `05_release_gate/STATUS.tsv`、`membership_waterfall.tsv` 和 `benchmark_region_metrics.tsv`。
