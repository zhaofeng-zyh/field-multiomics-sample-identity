#!/usr/bin/env bash
# T5-1 面板抽稀复现（Methods 中 thinning step 的脚本化复现）。
# 规则（2026-10-02 由已登记产物反推并逐字节复现）：
#   _all_alleles.tsv = bcftools query '%CHROM\t%POS\t%REF\t%ALT' anchor6_exonic.vcf.gz（VCF 原序，1,262,117 行）
#   panel_v2         = 其中 NR % 63 == 1 的行（第 1、64、127… 行，系统抽样 1/63），REF,ALT 合并为一列 → 20,034 位点
# 判据：重建的 all_alleles 与 panel 与已登记文件【解压后逐字节一致】，否则 exit 1。gz 字节一致只报告、不作判据（bgzip 版本相关）。
# 用法：thin_panel_v2.sh <全新输出目录>
set -euo pipefail; export LC_ALL=C
BIN=${BIN:-$(dirname "$(command -v bcftools || echo ./bcftools)")}
FP=${FP:-${DATA_DIR:-.}/analysis/fp}
A6=${A6:-$FP/panel/anchor6_exonic.vcf.gz}
REG_ALL=${REG_ALL:-$FP/panel_v2/_all_alleles.tsv}
REG=${REG:-$FP/panel_v2/panel_alleles.tsv.gz}
N_ALL=${N_ALL:-1262117}; N_PANEL=${N_PANEL:-20034}; STEP=63; OFFSET=1
die(){ echo "FATAL: $*" >&2; exit 2; }
O=${1:?用法：thin_panel_v2.sh <全新输出目录>}
[ ! -e "$O" ] || die "输出目录已存在：$O"
mkdir -p "$O" || die "建目录失败（该节点是否只读？）：$O"
( : > "$O/.probe" && rm -f "$O/.probe" ) || die "输出目录不可写：$O"
for x in bcftools bgzip tabix; do [ -x "$BIN/$x" ] || die "缺工具 $BIN/$x"; done
for f in "$A6" "$REG_ALL" "$REG"; do [ -s "$f" ] || die "缺输入 $f"; done
"$BIN/bcftools" query -f '%CHROM\t%POS\t%REF\t%ALT\n' "$A6" > "$O/all_alleles.tsv"
n_all=$(wc -l < "$O/all_alleles.tsv")
awk -F'\t' -v k=$STEP -v r=$OFFSET 'BEGIN{OFS="\t"} NR%k==r{print $1,$2,$3","$4}' "$O/all_alleles.tsv" > "$O/panel_alleles.tsv"
n_pan=$(wc -l < "$O/panel_alleles.tsv")
"$BIN/bgzip" -c "$O/panel_alleles.tsv" > "$O/panel_alleles.tsv.gz"
"$BIN/tabix" -s1 -b2 -e2 "$O/panel_alleles.tsv.gz"
c_all=FAIL; cmp -s "$O/all_alleles.tsv" "$REG_ALL" && c_all=PASS
c_pan=FAIL; cmp -s "$O/panel_alleles.tsv" <(zcat "$REG") && c_pan=PASS
c_gz=differ; cmp -s "$O/panel_alleles.tsv.gz" "$REG" && c_gz=identical
{ printf 'item\tvalue\n'
  printf 'rule\tNR%%%d==%d of bcftools query CHROM POS REF ALT (VCF order)\n' $STEP $OFFSET
  printf 'n_all\t%s\nn_panel\t%s\n' "$n_all" "$n_pan"
  printf 'all_alleles_vs_registered\t%s\npanel_vs_registered_decompressed\t%s\ngz_bytes_vs_registered(info)\t%s\n' $c_all $c_pan $c_gz
  printf 'bcftools\t%s\n' "$("$BIN/bcftools" --version | head -1)"
  sha256sum "$A6" "$REG_ALL" "$REG" "$O/all_alleles.tsv" "$O/panel_alleles.tsv" "$O/panel_alleles.tsv.gz" | awk '{printf "sha256\t%s  %s\n",$1,$2}'
} > "$O/receipt.tsv"
cat "$O/receipt.tsv"
[ "$n_all" -eq "$N_ALL" ] && [ "$n_pan" -eq "$N_PANEL" ] && [ $c_all = PASS ] && [ $c_pan = PASS ] \
  && echo "[T5-1] PASS 抽稀规则逐位点复现已登记面板" || { echo "[T5-1] FAIL"; exit 1; }
