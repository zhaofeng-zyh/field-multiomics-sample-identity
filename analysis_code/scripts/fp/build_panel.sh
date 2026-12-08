#!/usr/bin/env bash
# 指纹 Step1：从 WGS 锚点 VCF 构建外显子 SNP panel（RNA 只覆盖外显子，位点必须落其中）
# 说明：WGS VCF 为普通 gzip（非 bgzip）无法索引 → 全程流式 -T 过滤。
# 输出：${DATA_DIR:-.}/analysis/fp/panel/
set -uo pipefail
export PATH=${WGS_ENV:+$WGS_ENV/bin:}$PATH
P=${DATA_DIR:-.}/analysis/fp/panel
V6="${DATA_DIR:-.}/wgs_delivery/analysis_results/wgs_6gardens_delivery/03.Variation/pop.snp.vcf.gz"
V11="${DATA_DIR:-.}/wgs_delivery/analysis_results/wgs_11sam_delivery/03.Variation/pop.snp.vcf.gz"

echo "[$(date '+%F %T')] 开始：流式过滤 6 锚点 VCF（外显子内 双等位SNP QUAL>=100 无缺失 多态）"
bcftools view -T "$P/exons_merged.bed" -m2 -M2 -v snps \
  -i 'QUAL>=100 && F_MISSING==0 && AC>0 && AC<AN && INFO/DP>=15' \
  "$V6" -Oz -o "$P/anchor6_exonic.vcf.gz" 2>"$P/_v6.err"
echo "[$(date '+%F %T')] 6锚点候选位点: $(bcftools view -H "$P/anchor6_exonic.vcf.gz" 2>/dev/null | wc -l)"

echo "[$(date '+%F %T')] 流式过滤 景迈11 VCF（同标准，用于景迈树间分辨）"
bcftools view -T "$P/exons_merged.bed" -m2 -M2 -v snps \
  -i 'QUAL>=100 && F_MISSING==0 && AC>0 && AC<AN && INFO/DP>=25' \
  "$V11" -Oz -o "$P/jm11_exonic.vcf.gz" 2>"$P/_v11.err"
echo "[$(date '+%F %T')] 景迈11候选位点: $(bcftools view -H "$P/jm11_exonic.vcf.gz" 2>/dev/null | wc -l)"

# 位点并集 → panel（园级分辨 + 景迈树间分辨）
bcftools query -f '%CHROM\t%POS\n' "$P/anchor6_exonic.vcf.gz" 2>/dev/null > "$P/_s6.tsv"
bcftools query -f '%CHROM\t%POS\n' "$P/jm11_exonic.vcf.gz"    2>/dev/null > "$P/_s11.tsv"
sort -k1,1 -k2,2n -u "$P/_s6.tsv" "$P/_s11.tsv" > "$P/sites_union_all.tsv"
echo "[$(date '+%F %T')] 并集位点: $(wc -l < "$P/sites_union_all.tsv")"

# 均匀抽样 ~20k 位点（比原 5k 更稳；RNA 覆盖会再筛掉一批）
N=$(wc -l < "$P/sites_union_all.tsv"); TARGET=20000
if [ "$N" -gt "$TARGET" ]; then
  awk -v n="$N" -v t="$TARGET" 'NR % int(n/t+1) == 0' "$P/sites_union_all.tsv" > "$P/sites_panel.tsv"
else
  cp "$P/sites_union_all.tsv" "$P/sites_panel.tsv"
fi
echo "[$(date '+%F %T')] 最终 panel 位点: $(wc -l < "$P/sites_panel.tsv")"
# mpileup 用的 BED（0-based）
awk 'BEGIN{OFS="\t"}{print $1,$2-1,$2}' "$P/sites_panel.tsv" > "$P/sites_panel.bed"
echo "[$(date '+%F %T')] 完成。"
