# Quartet LCL5 VEP/ClinVar somatic annotation and pangenome-rescued cases

本包执行两个彼此独立的只读任务：

1. 对冻结的 1,613 条 review registry 做 Ensembl REST VEP 注释，并与运行日下载的 ClinVar GRCh38 VCF 进行精确等位基因匹配；
2. 从既有 IGV review master 中按 variant ID 提取 16 张 pangenome-rescued 原始截图，供本地制作主图和补充图。

注释和案例选择不得改变 `truth_tier`、`interim_partition` 或 callable 状态。

## 服务器运行

```bash
cd /path/to/quartet-somatic-benchmark/workflow/modules/09a_vep_clinvar_annotation
chmod +x run.sh scripts/*.py scripts/*.sh

# 在线 VEP + 最新 ClinVar；建议放后台
nohup bash run.sh annotate > ../Quartet_VEP_ClinVar_annotation_$(date +%Y%m%d_%H%M%S).log 2>&1 &

# 从既有IGV结果中提取16张原图
bash run.sh collect-igv

# 审计
bash run.sh audit
```

正式复现应设置 `CLINVAR_VCF` 为已归档、checksum 已冻结的 ClinVar VCF；不设置时才从 `CLINVAR_URL` 获取。Ensembl REST 原始 JSON、release metadata、ClinVar文件和来源合同均进入 checksum manifest。最终回传由 `bash run.sh bundle` 生成的 tar.gz 及 sha256。
