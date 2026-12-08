#!/usr/bin/env bash
# 且缺 R 包与生信工具版本。本脚本把"版本从哪来"变成可重跑的，而不是手写一次就固化。
set -uo pipefail
O="$(cd "$(dirname "$0")" && pwd)"
{
  echo "# 环境快照（由 env/collect_env.sh 生成，可重跑）"
  echo "# 生成主机: $(hostname -s)   内核: $(uname -r)"
  echo
  echo "## 解释器"
  for py in python3 ${CONDA_PYTHON:-}; do
    command -v "$py" >/dev/null 2>&1 && printf "%-42s %s\n" "$py" "$("$py" --version 2>&1)"
  done
  command -v Rscript >/dev/null 2>&1 && printf "%-42s %s\n" "Rscript" "$(Rscript --version 2>&1 | head -1)"
  echo
  echo "## R 包（脚本实际 library() 的）"
  Rscript -e 'for (p in c("ggplot2","patchwork","edgeR","limma","scales","sommer","data.table")) {
      v <- tryCatch(as.character(packageVersion(p)), error=function(e) "未安装")
      cat(sprintf("%-42s %s\n", p, v)) }' 2>/dev/null
  echo
  echo "## 生信工具"
  for t in bcftools samtools bwa bwa-mem2 hisat2 featureCounts; do
    p=$(command -v "$t" 2>/dev/null || echo ${WGS_ENV:-.}/bin/$t)
    if [ -x "$p" ]; then printf "%-42s %s\n" "$t ($p)" "$("$p" --version 2>&1 | head -1)"
    else printf "%-42s %s\n" "$t" "当前 PATH 不可见（分析在专用 env 内执行，见下）"; fi
  done
  echo
  echo "## 说明"
  echo "比对与计数在 wgs conda 环境（WGS_ENV）与 miniforge3 环境内执行；本快照记录的是可复现所需的版本，"
  echo "不代表这些工具在任意登录 shell 的 PATH 中可见。语法检查通过 ≠ 环境可重建。"
} > "$O/versions.txt"
Rscript -e 'writeLines(capture.output(sessionInfo()))' > "$O/R_sessionInfo.txt" 2>/dev/null
${CONDA_PYTHON:-python3} -m pip freeze > "$O/python_pip_freeze.txt" 2>/dev/null || \
  python3 -m pip freeze > "$O/python_pip_freeze.txt" 2>/dev/null
echo "已生成: versions.txt / R_sessionInfo.txt / python_pip_freeze.txt"
