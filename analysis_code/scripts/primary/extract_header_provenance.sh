#!/usr/bin/env bash
# Records the aligner/counter versions and parameters actually used, read from the data files themselves:
# the @PG header line of every RNA BAM and the header line of the count matrix. Paths are reduced to basenames.
# Output (TSV): sample, hisat2_version, hisat2_options (paths removed), samtools_sort_version; then a featureCounts line.
set -euo pipefail
SAMTOOLS=${SAMTOOLS:-samtools}
BAMDIR=${BAMDIR:-${DATA_DIR:-.}/analysis/02_transcriptome_zijuan/bam}
COUNTS=${COUNTS:-${DATA_DIR:-.}/analysis/02_transcriptome_zijuan/counts_all.txt}
[ -x "$SAMTOOLS" ] || { echo "FATAL missing $SAMTOOLS" >&2; exit 2; }
n=0
printf "sample\thisat2_version\thisat2_options\tsamtools_sort_version\n"
for b in "$BAMDIR"/*.sorted.bam; do
  s=$(basename "$b" .sorted.bam)
  h=$("$SAMTOOLS" view -H "$b")
  hv=$(grep -P '^@PG\tID:hisat2\t' <<<"$h" | grep -oP 'VN:\K[^\t]+' || echo NA)
  ho=$(grep -P '^@PG\tID:hisat2\t' <<<"$h" | grep -oP 'CL:"\K[^"]+' | tr ' ' '\n' \
       | awk 'prev=="-x"||prev=="--summary-file"||prev=="-1"||prev=="-2"||prev=="-p"{prev=$0; next} /^\//{prev=$0; next} NR>1{printf "%s ", $0} {prev=$0}' || true)
  sv=$(grep -P '^@PG\tID:samtools\t' <<<"$h" | grep -oP 'VN:\K[^\t]+' | head -1 || echo NA)
  printf "%s\t%s\t%s\t%s\n" "$s" "$hv" "${ho% }" "$sv"; n=$((n+1))
done
fc=$(head -1 "$COUNTS" | grep -oP 'Program:featureCounts v[0-9.]+' || echo NA)
fo=$(head -1 "$COUNTS" | grep -oP 'Command:\K.*' | tr ' ' '\n' | tr -d '"' | awk '/^\//{next} NR>1{printf "%s ", $0}')
printf "#featureCounts\t%s\t%s\t-\n" "$fc" "${fo% }"
echo "[done] $n BAM headers read" >&2
