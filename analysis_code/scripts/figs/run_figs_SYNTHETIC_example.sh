#!/usr/bin/env bash
# ⚠️ 用【合成算例】端到端跑通 Fig1-4。产出的图**不是论文的图**，不得用于任何科学结论。
# 目的只有一个：在拿不到真实数据时，证明这四个脚本连同 _fig_common.R 可以完整运行，
# 且 INPUT_CONTRACT.md 里的输入契约（字段/编码/行列/取值约束）被真实检验到。
# 真实数据的获取见 INPUT_CONTRACT.md 第四节。
set -uo pipefail
HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
command -v Rscript >/dev/null || { echo "FATAL: 需要 Rscript"; exit 2; }
EX="$(cd "$HERE/../.." && pwd)/example_data_SYNTHETIC"
if [ ! -f "$EX/.SYNTHETIC_EXAMPLE" ]; then
  echo "== 合成算例尚未生成，先生成 =="
  Rscript "$HERE/make_synthetic_example.R" || { echo "FATAL: 合成算例生成失败"; exit 3; }
fi
# 显式指向合成算例，避免误用同目录 figure_inputs.conf 里的真实路径
export TEA_INPUT_ROOT="$EX"
[ -n "${TEA_FIG_OUT:-}" ] && export TEA_FIG_OUT
unset TEA_FROZEN TEA_GTCHECK TEA_FPQC TEA_ALIGN TEA_COUNTS TEA_BRIDGE TEA_PA
OUT_PRE="${TEA_FIG_OUT:-}"
rc_all=0
for f in fig1_discovery_and_qc_blindspot fig2_fingerprint_heatmap fig3_sameplant_test fig4_before_after_correction; do
  echo "=== $f (SYNTHETIC) ==="
  Rscript "$HERE/$f.R"; rc=$?
  echo "    rc=$rc"; [ "$rc" -eq 0 ] || rc_all=1
done
# 输出目录：默认 <code>/figs_out_SYNTHETIC；可用 TEA_FIG_OUT 改到包外（避免把合成图留在投稿包里）
OUT="${TEA_FIG_OUT:-$(cd "$HERE/../.." && pwd)/figs_out_SYNTHETIC}"
echo "=== 产物（预期 4 图 x 2 格式 = 8 个文件）==="
ls -l "$OUT" 2>/dev/null
n=$(ls "$OUT"/Fig?_*.pdf "$OUT"/Fig?_*.png 2>/dev/null | wc -l)
echo "[count] 期望 8, 实得 $n"
[ "$n" -eq 8 ] || rc_all=1
echo "[退出码] $rc_all"
exit $rc_all
