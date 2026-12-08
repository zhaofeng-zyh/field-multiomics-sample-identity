#!/usr/bin/env bash
# v4(同日)：v3 exit 1，原因是某子目录无匹配时 grep 返回 1，在 pipefail 下使整段退出；加 || true。
# v3(同日)：v2 exit 1，原因是清单里链接不带 href="…" 形式，取名正则没匹配上；改为直接匹配文件名。
# 2026-11-14 v2：github.com 下载超时（v1 exit 2），改从清华 bioconda 镜像取官方构建包。
# 下载 somalier / ngscheckmate（bioconda 构建包）
# 安装位置：$TOOLS_DIR/somalier/<版本> ; $TOOLS_DIR/ngscheckmate/<版本>
set -euo pipefail
DOWNLOAD_PUBLIC=1
DOWNLOAD_SHARED_DEST=${TOOLS_DIR:-./tools}
DOWNLOAD_INPLACE_LINK=-
DOWNLOAD_CHUNK_BYTES=16777216
DOWNLOAD_PARALLEL=4
export DOWNLOAD_PUBLIC DOWNLOAD_SHARED_DEST DOWNLOAD_INPLACE_LINK DOWNLOAD_CHUNK_BYTES DOWNLOAD_PARALLEL
if [ -n "${DOWNLOAD_GUARD:-}" ]; then . "$DOWNLOAD_GUARD"; else download_guard_require(){ :; }; download_guard_require_direct_line(){ :; }; download_guard_require_sharded(){ :; }; fi
HOST=mirrors.tuna.tsinghua.edu.cn
BASE=https://$HOST/anaconda/cloud/bioconda
STAGE=${DATA_DIR:-.}/scratch/tea_fp_tools_20261114; mkdir -p "$STAGE"
probe="$STAGE/.w$$"; : > "$probe" 2>/dev/null || { echo "FATAL $STAGE 不可写"; exit 5; }; rm -f "$probe"
download_guard_require 1000000000 "download -> $HOST"
download_guard_require_direct_line "$HOST"
download_guard_require_sharded "$DOWNLOAD_CHUNK_BYTES" "$DOWNLOAD_PARALLEL"
get(){ aria2c --allow-overwrite=true --file-allocation=none -x "$DOWNLOAD_PARALLEL" -s "$DOWNLOAD_PARALLEL" \
         -k "$DOWNLOAD_CHUNK_BYTES" --retry-wait=5 -m 5 --console-log-level=warn --summary-interval=0 --connect-timeout=30 -t 120 \
         -d "$STAGE" -o "$2" "$1"; [ -s "$STAGE/$2" ] || { echo "FATAL $2 为空"; exit 7; }; }
for sub in linux-64 noarch; do get "$BASE/$sub/" "listing_$sub.html"; done
pick(){ # $1=包名前缀 ；在两个子目录的清单里取版本号最大的一个
  for sub in linux-64 noarch; do
    grep -o "$1-[0-9][A-Za-z0-9._-]*\.\(tar\.bz2\|conda\)" "$STAGE/listing_$sub.html" | sort -u | sed "s|^|$sub/|" || true
  done | sort -t/ -k2 -V | tail -n 1; }
for p in somalier ngscheckmate; do
  f=$(pick "$p"); [ -n "$f" ] || { echo "FATAL 镜像清单里找不到 $p"; exit 6; }
  echo "PICK $p => $f"; get "$BASE/$f" "$(basename "$f")"
done
rm -f "$STAGE"/listing_*.html
( cd "$STAGE" && sha256sum somalier-* ngscheckmate-* > SHA256.txt && cat SHA256.txt && ls -l )
echo DL_DONE
