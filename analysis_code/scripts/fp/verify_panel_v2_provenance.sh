#!/usr/bin/env bash
# Provenance check for the frozen 20,034-site candidate panel (panel_v2/panel_alleles.tsv.gz).
# The thinning step that produced panel_v2 is reproduced site for site by thin_panel_v2.sh (every 63rd site
# of the anchor call set in VCF order, starting with the first). This check is independent of it and verifies the property the
# manuscript relies on: every panel_v2 site, with its REF/ALT alleles, is present in the six-anchor
# exonic WGS call set produced by build_panel.sh (biallelic SNP, QUAL>=100, no missing genotype,
# INFO/DP>=15, polymorphic among the six anchors: AC>0 && AC<AN).
set -euo pipefail; export LC_ALL=C
BCF=${BCF:-bcftools}
FP=${FP:-${DATA_DIR:-.}/analysis/fp}
A6="$FP/panel/anchor6_exonic.vcf.gz"; PV="$FP/panel_v2/panel_alleles.tsv.gz"
for f in "$BCF" ; do [ -x "$f" ] || { echo "FATAL: missing $f"; exit 2; }; done
for f in "$A6" "$PV"; do [ -s "$f" ] || { echo "FATAL: missing $f"; exit 2; }; done
n_pv=$(zcat "$PV" | wc -l)
n_a6=$("$BCF" view -H "$A6" 2>/dev/null | wc -l)
matched=$(join -t $'\t' <(zcat "$PV" | awk -F'\t' '{print $1":"$2"\t"$3}' | sort) \
                         <("$BCF" query -f '%CHROM:%POS\t%REF,%ALT\n' "$A6" 2>/dev/null | sort) \
          | awk -F'\t' '$2==$3' | wc -l)
echo "panel_v2_sites=$n_pv anchor6_exonic_sites=$n_a6 panel_sites_matching_anchor_position_and_alleles=$matched"
[ "$n_pv" -eq 20034 ] && [ "$matched" -eq "$n_pv" ] && echo "OK" || { echo "FAIL"; exit 1; }
