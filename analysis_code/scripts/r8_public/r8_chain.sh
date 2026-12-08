#!/usr/bin/env bash
# 阶段机 + 内容寻址幂等（不用 .done 当永久通行证）。跑在 gpu（可写冷盘）。
# 守护教训已内置：解释器/工具路径钉死 · 先等再判 · 每步产物校验 · 脚本落实盘
set -uo pipefail
export PATH=${WGS_ENV:+$WGS_ENV/bin:}$PATH; export LC_ALL=C
W=${DATA_DIR:-.}/project/_analysis/21_R8_public_replication_20260829
COLD=${DATA_DIR:-.}/cold_storage/tea_R8_PRJNA562973/fastq
REDL_A=${DATA_DIR:-.}/scratch/tea_multiomics/R8/fastq_redl3
REDL_B=${DATA_DIR:-.}/scratch/tea_multiomics/R8/fastq_redl
LIST12=$W/list/redo12.txt
log(){ echo "[$(TZ=Asia/Shanghai date '+%F %T CST')][chain] $*"; }

# 12 个待重做名单 = 3(redl3) + 9(redl9)
{ printf '%s\n' SRR10052184 SRR10052228 SRR10052315; cat $W/list/phase_fail_9.txt; } | sort -u > "$LIST12"
[ "$(wc -l < "$LIST12")" -eq 12 ] || { log "名单≠12"; exit 30; }

log "== 阶段1：等 12 个重下（每 120s 查一次，上限 12h）=="
for i in $(seq 1 360); do
  n=0
  while read r; do
    { [ -s "$REDL_A/$r.2M.fastq.gz" ] && [ -f "$REDL_A/$r.done" ]; } || \
    { [ -s "$REDL_B/$r.2M.fastq.gz" ] && [ -f "$REDL_B/$r.done" ]; } && n=$((n+1))
  done < "$LIST12"
  [ "$n" -eq 12 ] && break
  [ "$i" -eq 360 ] && { log "12h 超时，仅 $n/12"; exit 31; }
  sleep 120
done
log "12/12 重下齐"

log "== 阶段2：相位门（§12p，重下脚本已内检，此为独立复检）=="
fail=0
while read r; do
  f="$REDL_A/$r.2M.fastq.gz"; [ -s "$f" ] || f="$REDL_B/$r.2M.fastq.gz"
  read n bad < <(zcat "$f" 2>/dev/null | awk 'NR%4==1 && substr($0,1,1)!="@"{b++} NR%4==3 && substr($0,1,1)!="+"{b++} END{print NR, b+0}')
  [ "$n" -eq 8000000 ] && [ "$bad" -eq 0 ] || { log "相位门 FAIL: $r n=$n bad=$bad"; fail=$((fail+1)); }
done < "$LIST12"
[ "$fail" -eq 0 ] || exit 32
log "相位门 12/12 PASS"

log "== 阶段3：搬冷盘 =="
while read r; do
  [ -s "$COLD/$r.2M.fastq.gz" ] && continue
  for d in "$REDL_A" "$REDL_B"; do
    [ -s "$d/$r.2M.fastq.gz" ] && { mv "$d/$r.2M.fastq.gz" "$d/$r.done" "$COLD/" 2>/dev/null || cp "$d/$r.2M.fastq.gz" "$d/$r.done" "$COLD/"; break; }
  done
done < "$LIST12"
NC=$(ls "$COLD"/*.2M.fastq.gz | wc -l)
[ "$NC" -eq 408 ] || { log "冷盘 $NC ≠ 408"; exit 33; }
log "冷盘 408/408"

log "== 阶段4：重比对 12 个 =="
{ head -1 $W/list/ENA_filereport.tsv; /usr/bin/grep -Ff "$LIST12" $W/list/ENA_filereport.tsv; } > $W/list/_redo12_align.tsv
ENA_LIST=$W/list/_redo12_align.tsv WORKER=CHAIN THREADS=8 bash $W/r8_align.sh
# 校验 12 个 panel BAM 齐
miss=0; while read r; do
  { [ -s "$W/align/bam/$r.panel.bam" ] || [ -s "${DATA_DIR:-.}/scratch/tea_multiomics/R8align/bam/$r.panel.bam" ]; } || { log "缺 BAM: $r"; miss=$((miss+1)); }
done < "$LIST12"
[ "$miss" -eq 0 ] || exit 34
log "重比对 12/12 齐"

log "== 阶段5：联合调用 + gtcheck（内含 408 全量断言）=="
bash $W/r8_geno.sh || exit 35

log "== 全链完成 =="
TS=$(TZ=Asia/Shanghai date '+%F %T CST')
{ echo "R8_CHAIN_DONE $TS"
  echo "gtcheck: $(wc -l < $W/out/gtcheck_408.txt) 行"
  echo "final vcf: $(ls -la $W/geno/r8_final.vcf.gz | awk '{print $5}') B"
} > $W/CHAIN_DONE_20260902.txt
log "标记已写 $W/CHAIN_DONE_20260902.txt"
