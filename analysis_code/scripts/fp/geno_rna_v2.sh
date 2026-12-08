#!/usr/bin/env bash
# 指纹重建 v2（修复旧版 5 处硬伤）：165 RNA BAM 在固定等位 panel 上【联合调用】
#  修①不 merge-0(缺失保持 ./.)②按染色体分块非按园/组织分批③固定 REF/ALT 全样本共用(-C alleles)
#  ④gtcheck --use GT ⑤set -e + 产物非空校验。低 DP(<6) 基因型置缺失。
set -euo pipefail
export PATH=${WGS_ENV:+$WGS_ENV/bin:}$PATH; export LC_ALL=C
FP=${DATA_DIR:-.}/analysis/fp
REF=${DATA_DIR:-.}/analysis/ref_zijuan/genome.fasta
PANEL="$FP/panel_v2/panel_alleles.tsv.gz"
BAMDIR=${DATA_DIR:-.}/analysis/02_transcriptome_zijuan/bam
G="$FP/geno_v2"; mkdir -p "$G/chrom"; mkdir -p "$FP/out_v2"
log(){ echo "[$(date '+%F %T')] $*"; }

ls "$BAMDIR"/*.sorted.bam | sort > "$G/all_bams.txt"
log "RNA BAM: $(wc -l < "$G/all_bams.txt") | panel: $(zcat "$PANEL"|wc -l) 位点"
zcat "$PANEL" | cut -f1 | uniq > "$G/chroms.txt"

call_chrom(){
  local c="$1"; local out="$G/chrom/${c}.vcf.gz"
  [ -s "$out" ] && bcftools index -n "$out" >/dev/null 2>&1 && { echo "[skip] $c"; return 0; }
  bcftools mpileup -f "$REF" -T "$PANEL" -r "$c" -b "$G/all_bams.txt" \
      -a FORMAT/AD,FORMAT/DP -q 20 -Q 20 -d 250 -Ou 2>"$G/chrom/${c}.mp.err" \
    | bcftools call -m -C alleles -T "$PANEL" -Oz -o "$out" 2>"$G/chrom/${c}.call.err"
  bcftools index -f "$out"
  echo "[done] $c: $(bcftools view -H "$out" 2>/dev/null | wc -l) 位点"
}
export -f call_chrom; export FP REF PANEL G BAMDIR

log "联合调用（按染色体分块 -P3，全样本共用固定等位）..."
cat "$G/chroms.txt" | xargs -P 3 -I{} bash -c 'call_chrom "$@"' _ {}
# 校验每条染色体都出
while read c; do [ -s "$G/chrom/${c}.vcf.gz" ] || { log "缺 $c"; exit 21; }; done < "$G/chroms.txt"

log "concat（同样本、缺失保持 ./.，绝不 merge-0）..."
ls "$G"/chrom/*.vcf.gz | sort -V > "$G/vcflist.txt"
bcftools concat -f "$G/vcflist.txt" -Oz -o "$G/rna_geno_raw.vcf.gz"; bcftools index -f "$G/rna_geno_raw.vcf.gz"
NRAW=$(bcftools view -H "$G/rna_geno_raw.vcf.gz"|wc -l); log "raw 位点 $NRAW × $(bcftools query -l "$G/rna_geno_raw.vcf.gz"|wc -l) 样本"
[ "$NRAW" -gt 1000 ] || { log "raw 位点异常少"; exit 22; }

log "低 DP(<6) 基因型置缺失（保持 ./.,不伪造 0/0）..."
bcftools filter -e 'FMT/DP<6' -S . "$G/rna_geno_raw.vcf.gz" -Oz -o "$G/rna_geno_dp.vcf.gz"; bcftools index -f "$G/rna_geno_dp.vcf.gz"

log "QC:双等位 SNP + 样本缺失<0.3 + 多态..."
bcftools view -m2 -M2 -v snps -i 'F_MISSING<0.3 && AC>0 && AC<AN' "$G/rna_geno_dp.vcf.gz" -Oz -o "$G/rna_geno_hq.vcf.gz"; bcftools index -f "$G/rna_geno_hq.vcf.gz"
NHQ=$(bcftools view -H "$G/rna_geno_hq.vcf.gz"|wc -l); log "HQ 位点 $NHQ"
[ "$NHQ" -gt 500 ] || { log "HQ 位点异常少"; exit 23; }

log "样本名清理 + reheader..."
bcftools query -l "$G/rna_geno_hq.vcf.gz" | sed 's|.*/||; s|\.sorted\.bam$||' > "$G/names.txt"
bcftools reheader -s "$G/names.txt" "$G/rna_geno_hq.vcf.gz" -o "$G/rna_geno_final.vcf.gz"; bcftools index -f "$G/rna_geno_final.vcf.gz"

log "每样本 call-rate..."
paste <(cat "$G/names.txt") <(bcftools query -f '[%GT\n]' "$G/rna_geno_final.vcf.gz" | awk -v n="$NHQ" '{if($0!="./."&&$0!=".")c++} NR%1==0{} END{}' 2>/dev/null; true) >/dev/null 2>&1 || true
bcftools stats -s - "$G/rna_geno_final.vcf.gz" 2>/dev/null | grep "^PSC" > "$FP/out_v2/per_sample_stats.txt" || true

log "gtcheck --use GT（全对全一致性）..."
bcftools gtcheck --use GT "$G/rna_geno_final.vcf.gz" > "$FP/out_v2/gtcheck.txt" 2>"$FP/out_v2/_gtcheck.err"
[ -s "$FP/out_v2/gtcheck.txt" ] || { log "gtcheck 输出为空"; exit 24; }
log "重建完成：rna_geno_final.vcf.gz（$NHQ 位点 × $(bcftools query -l "$G/rna_geno_final.vcf.gz"|wc -l) 样本）; gtcheck→out_v2/"
