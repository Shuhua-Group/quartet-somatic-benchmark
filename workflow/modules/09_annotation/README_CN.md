# LCL5 final membership-stratified annotation summary v0.1.0

本包不重新调用VEP或下载ClinVar。它将已冻结的1,613位点VEP/ClinVar注释与final membership integration v0.1.1逐等位基因连接，重新生成最终release分层表、功能优先级清单、Source Data和投稿级描述性图。

## 科学边界

- membership与scoring严格分离；主scoring分母为1,192，reference-specific scoring为19/14。
- 功能优先定义为missense、stop gained/lost、start lost或canonical splice donor/acceptor后果。
- 注释不改变IGV、membership、callable或scoring资格。
- ClinVar `NO_RECORD`不等于良性，也不等于没有somatic/oncogenic意义。
- release层是确定性集合而非独立生物学样本，因此只报告计数/比例，不计算P值。

## 运行

```bash
ROOT=/path/to/quartet-analysis
PKG="$ROOT/quartet-lcl5-final-annotation-summary-0.1.0"
cd "$PKG"
chmod 750 run.sh tests/run_tests.sh scripts/*.py
bash run.sh test
bash run.sh preflight

LOG="$ROOT/Quartet_final_annotation_summary_$(date +%Y%m%d_%H%M%S).log"
nohup env PROJECT_ROOT="$ROOT" bash run.sh all > "$LOG" 2>&1 &
echo "PID=$! LOG=$LOG"
```

若服务器上的冻结注释文件位于其他目录，仅覆盖`ANNOTATION_TSV`，不得修改预期SHA256：

```bash
ANNOTATION_TSV=/exact/path/review_registry_1613.vep.clinvar.tsv \
  bash run.sh preflight
```

完成后运行`bash run.sh bundle`回传结果与SHA256。
