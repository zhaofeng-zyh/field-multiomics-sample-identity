#!/usr/bin/env bash
# S1: panel 可迁移性与判据经验特异度。判据见 _frozen/PREREG_S1_..._v1.md（冻结先于结果）
set -euo pipefail
D=${DATA_DIR:-.}/project/_analysis/48_S1_panel_transferability_20260905
BAMDIR=${DATA_DIR:-.}/project/_analysis/03_WGS_23TMS/bam
REF=${DATA_DIR:-.}/analysis/ref_zijuan/genome.fasta
BED=${BED_OVERRIDE:-${DATA_DIR:-.}/project/_analysis/15_M1M2_run_20260828/review_20260828/sites_final5985.bed}
OUT=${OUT_OVERRIDE:-$D/out}
BCF=${BCF:-bcftools}
TAG=${TAG:-full}
mkdir -p "$OUT"

# 门 0：工具与输入必须存在，缺失即非零退出（不得把工具缺失伪装成通过）
for t in "$BCF"; do [ -x "$t" ] || { echo "FATAL: 缺工具 $t"; exit 2; }; done
[ -s "$REF" ] && [ -s "$REF.fai" ] || { echo "FATAL: 参考或fai缺失"; exit 2; }
[ -s "$BED" ] || { echo "FATAL: BED缺失 $BED"; exit 2; }

# 门 1：23 个 BAM 全部可读且有索引，缺一即作废（预注册 §6）
: > "$OUT/bamlist_$TAG.txt"
n=0
for b in "$BAMDIR"/*.bam; do
  r=$(readlink -f "$b")
  [ -s "$r" ] || { echo "FATAL: BAM不可读 $b"; exit 3; }
  { [ -s "$r.bai" ] || [ -s "${r%.bam}.bai" ] || [ -s "$r.csi" ]; } || { echo "FATAL: 缺索引 $r"; exit 3; }
  echo "$r" >> "$OUT/bamlist_$TAG.txt"; n=$((n+1))
done
[ "$n" -eq 23 ] || { echo "FATAL: BAM数=$n 期望23"; exit 3; }
echo "[gate1] 23 BAM 全部可读且有索引"

# 主计算：单次 mpileup 多样本。-a AD,DP 缺 DP 会让下游过滤删光全部记录（历史事故）
V="$OUT/panel23_$TAG.vcf.gz"
"$BCF" mpileup -f "$REF" -R "$BED" -a AD,DP -q 20 -Q 20 -d 100 \
       -b "$OUT/bamlist_$TAG.txt" -Ou 2> "$D/logs/mpileup_$TAG.err" \
  | "$BCF" call -m -Oz -o "$V.tmp" 2>> "$D/logs/mpileup_$TAG.err"
mv "$V.tmp" "$V"; "$BCF" index -f "$V"

# 门 2：FORMAT 必须含 DP，否则立即停（预注册 §6）
"$BCF" view -h "$V" | grep -q '##FORMAT=<ID=DP' || { echo "FATAL: FORMAT缺DP"; exit 4; }
echo "[gate2] FORMAT/DP 存在"

"$BCF" query -f '%CHROM\t%POS[\t%GT:%DP]\n' "$V" > "$OUT/gtdp_$TAG.tsv"
"$BCF" query -l "$V" > "$OUT/samples_$TAG.txt"
echo "[done] 位点行数=$(wc -l < "$OUT/gtdp_$TAG.tsv")  样本数=$(wc -l < "$OUT/samples_$TAG.txt")"
