#!/usr/bin/env bash
# 2026-11-14 补强第 4 项：回访(R9) 60 个 DNA 文库 + 困鹿山 15 个 RNA 叶文库，在 5,985 个位点上跑三套工具。
# 工具：somalier 0.3.7（SOMALIER）；NGSCheckMate 1.0.1（NCM_HOME）；bcftools（$WGS_ENV/bin 或 PATH）
set -euo pipefail
export PATH=${WGS_ENV:+$WGS_ENV/bin:}$PATH LD_LIBRARY_PATH=${WGS_ENV:+$WGS_ENV/lib:}${LD_LIBRARY_PATH:-}
D="${DATA_DIR:-.}/project/_analysis/72_truth_sensitivity_specificity_20261114"
P71="${DATA_DIR:-.}/project/_analysis/71_fingerprint_tool_comparison_20261114"
REF=${DATA_DIR:-.}/analysis/ref_zijuan/genome.fasta
RNABAM=${DATA_DIR:-.}/analysis/02_transcriptome_zijuan/bam
DNA=${DATA_DIR:-.}/scratch/tea_multiomics/R9_revisit_20261022/align
SOM=${SOMALIER:-somalier}
export NCM_HOME=${NCM_HOME:?set NCM_HOME to the NGSCheckMate directory}
R="$D/run"; mkdir -p "$R/vcf" "$R/som" "$R/ncm" "$R/log" "$R/joint"
export D P71 REF SOM R
SITES="$P71/panel/sites.vcf.gz"; BED="$P71/panel/sites.bed"
# 位点等位表（与 geno_rna_v2.sh 的 PANEL 同格式，只含最终 5,985 个位点）
bcftools query -f '%CHROM\t%POS\t%REF,%ALT\n' "$SITES" | bgzip -c > "$R/joint/panel5985.tsv.gz"; tabix -f -s1 -b2 -e2 "$R/joint/panel5985.tsv.gz"
[ "$(zcat "$R/joint/panel5985.tsv.gz" | wc -l)" -eq 5985 ] || { echo "FATAL 位点表行数不对"; exit 3; }
# 文库清单：60 个 DNA + 15 个困鹿山 RNA 叶文库
ls "$DNA"/*/*.panel500.bam | sort > "$R/dna_bams.txt"
for i in $(seq 1 15); do echo "$RNABAM/KL$i.sorted.bam"; done > "$R/rna_bams.txt"
[ "$(wc -l < "$R/dna_bams.txt")" -eq 60 ] || { echo "FATAL DNA BAM 数不是 60"; exit 3; }
while read -r b; do [ -s "$b" ] || { echo "FATAL 缺 $b"; exit 3; }; done < "$R/rna_bams.txt"
# 1) 逐文库：DNA 新算；RNA 复用 71 号目录已有的同命令产物（同位点、同参数）
one(){ b="$1"; s=$(basename "$b" .panel500.bam)
  [ -s "$R/vcf/$s.vcf" ] || { bcftools mpileup -f "$REF" -R "$BED" "$b" 2>"$R/log/$s.mp.err" | bcftools call -c -Ov -o "$R/vcf/$s.vcf.tmp" 2>"$R/log/$s.call.err" && mv "$R/vcf/$s.vcf.tmp" "$R/vcf/$s.vcf"; }
  [ -s "$R/som/$s.somalier" ] || SOMALIER_SAMPLE_NAME="$s" "$SOM" extract -d "$R/som" --sites "$SITES" -f "$REF" "$b" >"$R/log/$s.som.log" 2>&1
  echo "done $s"; }
export -f one; export BED SITES
xargs -a "$R/dna_bams.txt" -P 4 -I{} bash -c 'one "$1"' _ {} > "$R/log/_per_sample.log" 2>&1
for i in $(seq 1 15); do cp -f "$P71/run/vcf/KL$i.vcf" "$R/vcf/KL$i.vcf"; cp -f "$P71/run/som/KL$i.somalier" "$R/som/KL$i.somalier"; done
[ "$(ls "$R/vcf"/*.vcf | wc -l)" -eq 75 ] && [ "$(ls "$R/som"/*.somalier | wc -l)" -eq 75 ] || { echo "FATAL 逐文库产物不足 75"; exit 4; }
( cd "$R/som" && "$SOM" relate -o "$R/som/rel" "$R"/som/*.somalier > "$R/log/_relate.log" 2>&1 )
python3 "$NCM_HOME/ncm.py" -V -d "$R/vcf" -bed "$BED" -O "$R/ncm" -N ncm > "$R/log/_ncm.log" 2>&1
echo "somalier 对数 $(($(wc -l < "$R/som/rel.pairs.tsv")-1)) ; NGSCheckMate 对数 $(wc -l < "$R/ncm/ncm_all.txt")"
# 2) rnafp 一臂：按 geno_rna_v2.sh 的同一组命令对 75 个文库联合分型
cat "$R/dna_bams.txt" "$R/rna_bams.txt" > "$R/joint/all_bams.txt"
bcftools mpileup -f "$REF" -T "$R/joint/panel5985.tsv.gz" -R "$BED" -b "$R/joint/all_bams.txt" -a FORMAT/AD,FORMAT/DP -q 20 -Q 20 -d 250 -Ou 2>"$R/log/_joint.mp.err" \
  | bcftools call -m -C alleles -T "$R/joint/panel5985.tsv.gz" -Oz -o "$R/joint/raw.vcf.gz" 2>"$R/log/_joint.call.err"
bcftools index -f "$R/joint/raw.vcf.gz"
bcftools filter -e 'FMT/DP<6' -S . "$R/joint/raw.vcf.gz" -Oz -o "$R/joint/dp.vcf.gz"; bcftools index -f "$R/joint/dp.vcf.gz"
bcftools view -m2 -M2 -v snps -i 'F_MISSING<0.3 && AC>0 && AC<AN' "$R/joint/dp.vcf.gz" -Oz -o "$R/joint/hq.vcf.gz"; bcftools index -f "$R/joint/hq.vcf.gz"
bcftools query -l "$R/joint/hq.vcf.gz" | sed 's|.*/||; s|\.sorted\.bam$||; s|\.panel500\.bam$||' > "$R/joint/names.txt"
bcftools reheader -s "$R/joint/names.txt" "$R/joint/hq.vcf.gz" -o "$R/joint/final.vcf.gz"; bcftools index -f "$R/joint/final.vcf.gz"
NHQ=$(bcftools view -H "$R/joint/final.vcf.gz" | wc -l); echo "联合分型 HQ 位点 $NHQ × $(bcftools query -l "$R/joint/final.vcf.gz" | wc -l) 文库"
[ "$NHQ" -gt 500 ] || { echo "FATAL HQ 位点过少"; exit 5; }
bcftools gtcheck --use GT "$R/joint/final.vcf.gz" > "$R/joint/gtcheck.txt" 2>"$R/log/_gtcheck.err"
[ "$(grep -c '^DCv2' "$R/joint/gtcheck.txt")" -eq 2775 ] || { echo "FATAL gtcheck 对数不是 2775"; exit 6; }
echo RUN_DONE
