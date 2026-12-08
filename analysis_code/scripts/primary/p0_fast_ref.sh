#!/bin/bash
# Phase 0a (GFF3->GTF) + 0b (hisat2 index) for 紫娟 GWHBQCB
set -uo pipefail
source ~/miniconda3/etc/profile.d/conda.sh
REF=${DATA_DIR:-.}/data_hub/reference_genome/zijuan_assamica_GWHBQCB
OUT=${DATA_DIR:-.}/analysis/ref_zijuan
mkdir -p "$OUT/hisat2_index"
LOG="$OUT/_p0_fast.log"
log(){ echo "[$(date '+%F %T')] $*" | tee -a "$LOG"; }

log "==== P0_fast 开始: 紫娟 GFF->GTF + hisat2 索引 ===="

# ---- 装 gffread (小 env gxf) ----
if [ ! -x ~/miniconda3/envs/gxf/bin/gffread ]; then
  log "创建 gxf env (gffread+agat)..."
  conda create -y -n gxf -c conda-forge -c bioconda gffread agat >>"$LOG" 2>&1 || log "gxf 创建告警(见日志)"
fi

# ---- 解压 genome + gff ----
if [ ! -s "$OUT/genome.fasta" ]; then log "解压 genome.fasta"; zcat "$REF/GWHBQCB00000000.genome.fasta.gz" > "$OUT/genome.fasta"; fi
if [ ! -s "$OUT/genes.gff3" ]; then log "解压 genes.gff3"; zcat "$REF/GWHBQCB00000000.gff.gz" > "$OUT/genes.gff3"; fi
log "genome.fasta 序列数=$(grep -c '^>' "$OUT/genome.fasta")  gff3 行=$(wc -l < "$OUT/genes.gff3")"

# ---- 0a: GFF3 -> GTF ----
conda activate gxf
log "gffread GFF3->GTF"
gffread "$OUT/genes.gff3" -T -o "$OUT/genes.gtf" >>"$LOG" 2>&1
EXON=$(grep -cP '\texon\t' "$OUT/genes.gtf" 2>/dev/null || echo 0)
GID=$(grep -c 'gene_id' "$OUT/genes.gtf" 2>/dev/null || echo 0)
NGENE=$(grep -oP 'gene_id "\K[^"]+' "$OUT/genes.gtf" 2>/dev/null | sort -u | wc -l)
log "gffread GTF: exon行=$EXON, gene_id出现=$GID, 唯一基因=$NGENE"
# 兜底: 若 gffread 基因数异常, 用 agat
if [ "$NGENE" -lt 40000 ]; then
  log "gffread 基因数偏低($NGENE), 改用 agat"
  agat_convert_sp_gff2gtf.pl --gff "$OUT/genes.gff3" -o "$OUT/genes.agat.gtf" >>"$LOG" 2>&1
  [ -s "$OUT/genes.agat.gtf" ] && cp "$OUT/genes.agat.gtf" "$OUT/genes.gtf" && log "agat GTF 唯一基因=$(grep -oP 'gene_id \"\K[^\"]+' "$OUT/genes.gtf" | sort -u | wc -l)"
fi
conda deactivate

# ---- 0b: hisat2 索引 ----
conda activate rnaseq
log "hisat2-build 开始 (24 核, 基因组 $(du -h "$OUT/genome.fasta"|cut -f1))"
hisat2-build -p 24 "$OUT/genome.fasta" "$OUT/hisat2_index/zijuan" >>"$LOG" 2>&1
NHT2=$(ls "$OUT/hisat2_index"/zijuan*.ht2* 2>/dev/null | wc -l)
log "hisat2 索引文件数=$NHT2"
hisat2-inspect -s "$OUT/hisat2_index/zijuan" 2>/dev/null | head -3 | tee -a "$LOG"
log "==== P0_fast 完成 (GTF + $NHT2 个索引文件) ===="
