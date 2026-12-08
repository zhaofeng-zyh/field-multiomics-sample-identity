#!/usr/bin/env bash
# 复现稿件 Figure 1-4。按顺序执行即可；四脚本相互独立，顺序不影响结果。
# 随机性已固定（set.seed(20260829) + position_jitter(seed=) + ggrepel seed=），
# 同一环境重复执行应得到逐字节相同的 PNG。
# 输入路径见 _fig_common.R 顶部 P 列表；输出目录见其中的 OUT。
set -euo pipefail
HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
for f in fig1_discovery_and_qc_blindspot fig2_fingerprint_heatmap fig3_sameplant_test fig4_before_after_correction; do
  echo "=== $f ==="
  Rscript "$HERE/$f.R"
done
