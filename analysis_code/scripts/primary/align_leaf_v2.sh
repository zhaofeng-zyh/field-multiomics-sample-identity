#!/usr/bin/env bash
# A1满90叶：比对 KL7/KL12(困鹿山叶,百度重下的好clean数据)入counts。
# 参数严格复现现有158样(BAM @PG)：hisat2 --dta --no-mixed --no-discordant；featureCounts -p --countReadPairs -t exon -g gene_id。
# ★与旧align_leaf.sh区别：SRC指向重下目录(平铺命名);比对前加 gzip -t 完整性门禁(上次就是拿损坏fq比对翻车)。
set -uo pipefail
export PATH=${RNASEQ_ENV:+$RNASEQ_ENV/bin:}$PATH
REF=${DATA_DIR:-.}/analysis/ref_zijuan/hisat2_index/zijuan
GTF=${DATA_DIR:-.}/analysis/ref_zijuan/genes.gtf
SRC=${DATA_DIR:-.}/data_hub/vendor_RNA_delivery/transcriptome/_KL7_KL12_redownload_20260716/supplement   # 重下的好数据(平铺)
OUT=${DATA_DIR:-.}/analysis/02_transcriptome_zijuan/_align_new
BAM=${DATA_DIR:-.}/analysis/02_transcriptome_zijuan/bam
LOG="$OUT/align_leaf_v2.log"
mkdir -p "$OUT"
echo "[$(date '+%F %T')] align_leaf_v2 启动" | tee "$LOG"

# ── 门禁1：4个fq全部 gzip -t 通过才继续 ──
echo "[$(date '+%F %T')] gzip -t 完整性门禁" | tee -a "$LOG"
bad=0
for s in KL7 KL12; do for r in 1 2; do
  f="$SRC/${s}_pair${r}_clean.fq.gz"
  if [ ! -f "$f" ]; then echo "  ✗ 缺文件 $f" | tee -a "$LOG"; bad=1; continue; fi
  if gzip -t "$f" 2>/dev/null; then echo "  ✓ gzip-t OK $(basename "$f") ($(du -h "$f"|cut -f1))" | tee -a "$LOG"
  else echo "  ✗ gzip-t FAIL $(basename "$f") —— 下载不完整/损坏,中止" | tee -a "$LOG"; bad=1; fi
done; done
if [ "$bad" -ne 0 ]; then echo "[$(date '+%F %T')] 门禁未过,不比对。等下载完成/重下后再跑。" | tee -a "$LOG"; exit 1; fi
# 记录md5存档(与网盘"可能不正确"的md5比对参考)
for s in KL7 KL12; do for r in 1 2; do md5sum "$SRC/${s}_pair${r}_clean.fq.gz"; done; done > "$OUT/KL7_KL12_重下_md5.txt" 2>&1
echo "[$(date '+%F %T')] 门禁通过,md5存档 $OUT/KL7_KL12_重下_md5.txt" | tee -a "$LOG"

# ── 比对 ──
for s in KL7 KL12; do
  echo "[$(date '+%F %T')] $s 比对开始" | tee -a "$LOG"
  hisat2 -p 20 --dta --no-mixed --no-discordant -x "$REF" \
    -1 "$SRC/${s}_pair1_clean.fq.gz" -2 "$SRC/${s}_pair2_clean.fq.gz" \
    2>"$OUT/${s}.hisat2.log" \
  | samtools sort -@ 4 -m 2G -o "$BAM/${s}.sorted.bam" - 2>"$OUT/${s}.sort.log"
  samtools index "$BAM/${s}.sorted.bam"
  rate=$(grep "overall alignment rate" "$OUT/${s}.hisat2.log" | awk '{print $1}')
  echo "[$(date '+%F %T')] $s 完成，比对率 $rate" | tee -a "$LOG"
done

# ── featureCounts(仅2新样,同GTF同参数) ──
echo "[$(date '+%F %T')] featureCounts KL7/KL12" | tee -a "$LOG"
featureCounts -T 24 -p --countReadPairs -t exon -g gene_id -a "$GTF" \
  -o "$OUT/counts_KL7_KL12_v2.txt" "$BAM/KL7.sorted.bam" "$BAM/KL12.sorted.bam" 2>"$OUT/featurecounts_v2.log"

# ── 合并进 counts_all → counts_all_90leaf.txt(基因顺序校验) ──
echo "[$(date '+%F %T')] 合并 counts" | tee -a "$LOG"
Rscript -e '
old <- read.delim("${DATA_DIR:-.}/analysis/02_transcriptome_zijuan/counts_all.txt", comment.char="#", check.names=FALSE)
new <- read.delim("${DATA_DIR:-.}/analysis/02_transcriptome_zijuan/_align_new/counts_KL7_KL12_v2.txt", comment.char="#", check.names=FALSE)
stopifnot(nrow(old)==nrow(new), identical(as.character(old$Geneid), as.character(new$Geneid)))
m <- cbind(old, new[, 7:8, drop=FALSE])
colnames(m)[(ncol(old)+1):ncol(m)] <- c("KL7.sorted.bam","KL12.sorted.bam")
writeLines("# Merged: counts_all.txt(158) + KL7/KL12 v2(重下) = 满叶 (2026-07-16)", "${DATA_DIR:-.}/analysis/02_transcriptome_zijuan/counts_all_90leaf.txt")
suppressWarnings(write.table(m, "${DATA_DIR:-.}/analysis/02_transcriptome_zijuan/counts_all_90leaf.txt", sep="\t", quote=FALSE, row.names=FALSE, append=TRUE))
cat("合并完成: 原", ncol(old)-6, "样 + 2 =", ncol(m)-6, "样\n")
'
echo "[$(date '+%F %T')] 叶流程完成。下一步跑 a1_v5.R。" | tee -a "$LOG"
