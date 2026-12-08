#!/usr/bin/env bash
# 2026-11-14 在 rnafp 用的同一批 165 个 RNA BAM、同一组 5,985 个位点上运行 somalier 与 NGSCheckMate。
# 工具：somalier 0.3.7（环境变量 SOMALIER；依赖 $WGS_ENV/lib 的 libhts）
# 工具：NGSCheckMate 1.0.1（环境变量 NCM_HOME）
# NGSCheckMate 的 BAM 模式调用 samtools mpileup -u，samtools 1.23 已不支持，故按其 VCF 模式：逐文库 bcftools mpileup | bcftools call -c（与其内置命令同一调用器）。
set -euo pipefail
export PATH=${WGS_ENV:+$WGS_ENV/bin:}$PATH LD_LIBRARY_PATH=${WGS_ENV:+$WGS_ENV/lib:}${LD_LIBRARY_PATH:-}
D="${DATA_DIR:-.}/project/_analysis/71_fingerprint_tool_comparison_20261114"
REF=${DATA_DIR:-.}/analysis/ref_zijuan/genome.fasta
BAMDIR=${DATA_DIR:-.}/analysis/02_transcriptome_zijuan/bam
SOM=${SOMALIER:-somalier}
export NCM_HOME=${NCM_HOME:?set NCM_HOME to the NGSCheckMate directory}
R="$D/run"; mkdir -p "$R/vcf" "$R/som" "$R/ncm" "$R/log"
export D REF BAMDIR SOM R
ls "$BAMDIR"/*.sorted.bam | sort > "$R/all_bams.txt"
NB=$(wc -l < "$R/all_bams.txt"); [ "$NB" -eq 165 ] || { echo "FATAL BAM 数 $NB ≠ 165"; exit 3; }
one(){ b="$1"; s=$(basename "$b" .sorted.bam)
  if [ ! -s "$R/vcf/$s.vcf" ]; then
    bcftools mpileup -f "$REF" -R "$D/panel/sites.bed" "$b" 2>"$R/log/$s.mp.err" | bcftools call -c -Ov -o "$R/vcf/$s.vcf.tmp" 2>"$R/log/$s.call.err" && mv "$R/vcf/$s.vcf.tmp" "$R/vcf/$s.vcf"; fi
  if [ ! -s "$R/som/$s.somalier" ]; then
    SOMALIER_SAMPLE_NAME="$s" "$SOM" extract -d "$R/som" --sites "$D/panel/sites.vcf.gz" -f "$REF" "$b" >"$R/log/$s.som.log" 2>&1; fi
  echo "done $s"; }
export -f one
xargs -a "$R/all_bams.txt" -P 8 -I{} bash -c 'one "$1"' _ {} > "$R/log/_per_sample.log" 2>&1
NV=$(ls "$R/vcf"/*.vcf | wc -l); NS=$(ls "$R/som"/*.somalier | wc -l)
echo "VCF $NV ; somalier $NS"; [ "$NV" -eq 165 ] && [ "$NS" -eq 165 ] || { echo "FATAL 产物数不足"; exit 4; }
# v2(2026-11-14)：首次运行(作业 20261114T063741Z)在此以 exit 5 退出，原因是 CR11 覆盖极低（rnafp 原分析里同样如此），属数据本身而非故障。改为记录低位点文库、不中止；对比时剔除。
: > "$R/low_site_libs.txt"; for f in "$R/vcf"/*.vcf; do n=$(grep -vc '^#' "$f" || true); [ "$n" -gt 1000 ] || echo "$(basename "$f" .vcf) $n" >> "$R/low_site_libs.txt"; done
echo "低位点文库(<=1000): $(cat "$R/low_site_libs.txt" | tr "\n" ";")"; [ "$(wc -l < "$R/low_site_libs.txt")" -le 3 ] || { echo "FATAL 低位点文库超过 3 个"; exit 5; }
( cd "$R/som" && "$SOM" relate -o "$R/som/rel" "$R"/som/*.somalier > "$R/log/_relate.log" 2>&1 )
[ "$(($(wc -l < "$R/som/rel.pairs.tsv")-1))" -eq 13530 ] || { echo "FATAL somalier 对数 ≠ 13530"; exit 6; }
python3 "$NCM_HOME/ncm.py" -V -d "$R/vcf" -bed "$D/panel/sites.bed" -O "$R/ncm" -N ncm > "$R/log/_ncm.log" 2>&1
echo "NGSCheckMate 对数 $(wc -l < "$R/ncm/ncm_all.txt")"; [ "$(wc -l < "$R/ncm/ncm_all.txt")" -ge 13000 ] || { echo "FATAL NGSCheckMate 对数过少"; exit 7; }
"$SOM" 2>&1 | head -1; bcftools --version | head -1; python3 --version
echo RUN_DONE
