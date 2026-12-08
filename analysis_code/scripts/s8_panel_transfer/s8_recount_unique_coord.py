#!/usr/bin/env python3
"""S9 (panel transferability, 23 WGS cultivars) recount after independent recount.
Differences from s1_analyse.py: (1) one record per panel coordinate (the VCF has 5,999 records
for 5,985 coordinates because of indel records); (2) the record must be a SNP whose REF equals the
frozen panel REF and whose ALT (if any) is the panel ALT; (3) H2 reported under two definitions:
  H2g genotype-varying: >1 distinct genotype among callable individuals (original definition);
  H2a allele-level polymorphic: both panel alleles observed among callable individuals.
Thresholds unchanged (frozen PREREG_S1): DP>=6, callable site = >=ceil(0.9*23)=21 individuals,
H1 pass >=0.80, H2 pass >=0.50, H3 concordance threshold 0.93."""
import os, gzip, subprocess, math, itertools, json, sys, pathlib
D48 = pathlib.Path(os.path.join(os.environ.get("DATA_DIR", "."), "project/_analysis/48_S1_panel_transferability_20260905"))
HERE = pathlib.Path(__file__).resolve().parent
BCF = os.environ.get("BCF", "bcftools")
VCF = D48/"out/panel23_full.vcf.gz"
BED = pathlib.Path(os.path.join(os.environ.get("DATA_DIR", "."), "project/_analysis/15_M1M2_run_20260828/review_20260828/sites_final5985.bed"))
ALLELES = pathlib.Path(os.path.join(os.environ.get("DATA_DIR", "."), "analysis/fp/panel_v2/panel_alleles.tsv.gz"))   # frozen panel alleles
OUT = pathlib.Path(os.environ.get("S8_OUT", os.path.join(os.environ.get("DATA_DIR", "."), "project/_analysis/58_figures_final_20260923/s9_recount")))
DP_MIN, H1_IND_FRAC, H1_SITE_FRAC, H2_FRAC, CONC_THR = 6, 0.90, 0.80, 0.50, 0.93

bed = [tuple(l.split("\t")[:3]) for l in BED.read_text().splitlines() if l.strip()]
panel_sites = [(c, int(e)) for c, s, e in bed]           # BED end = 1-based POS
assert len(panel_sites) == len(set(panel_sites)) == 5985
pal = {}
for l in gzip.open(ALLELES, "rt").read().splitlines():
    c, p, ra = l.split("\t"); r, a = ra.split(","); pal[(c, int(p))] = (r, a)
miss = [s for s in panel_sites if s not in pal]
assert not miss, f"{len(miss)} panel sites lack frozen alleles"

samples = subprocess.run([BCF, "query", "-l", str(VCF)], capture_output=True, text=True, check=True).stdout.split()
n = len(samples); assert n == 23
q = subprocess.run([BCF, "query", "-f", "%CHROM\t%POS\t%REF\t%ALT[\t%GT:%DP]\n", str(VCF)],
                   capture_output=True, text=True, check=True).stdout.splitlines()
recs = {}
stats = {"records": len(q), "indel_or_nonpanel_dropped": 0}
for l in q:
    f = l.split("\t"); key = (f[0], int(f[1])); ref = f[2]; alts = [] if f[3] == "." else f[3].split(",")
    if key not in pal: continue
    pr, pa = pal[key]
    if len(ref) != 1 or any(len(a) != 1 for a in alts) or ref != pr or any(a != pa for a in alts):
        stats["indel_or_nonpanel_dropped"] += 1; continue
    assert key not in recs, f"duplicate SNP record at {key}"
    alle = [ref] + alts
    g = []
    for cell in f[4:]:
        gt, _, dp = cell.partition(":")
        dp = int(dp) if dp.isdigit() else 0
        if gt.replace("|", "/") in ("./.", "."): g.append((None, dp)); continue
        idx = gt.replace("|", "/").split("/")
        g.append(("/".join(sorted(alle[int(i)] for i in idx)), dp))
    recs[key] = g
stats["panel_coords_with_matched_snp_record"] = len(recs)
stats["panel_coords_without_matched_record"] = 5985 - len(recs)

need = math.ceil(H1_IND_FRAC * n)
callable_keys = [k for k in panel_sites if k in recs and sum(dp >= DP_MIN for _, dp in recs[k]) >= need]
h1 = len(callable_keys) / 5985
h2g = h2a = 0
for k in callable_keys:
    gts = {gt for gt, dp in recs[k] if gt is not None and dp >= DP_MIN}
    alleles = set("/".join(gts).split("/")) if gts else set()
    h2g += len(gts) > 1
    h2a += set(pal[k]) <= alleles
pairs = []
G = [recs[k] for k in panel_sites if k in recs]
for a, b in itertools.combinations(range(n), 2):
    m = t = 0
    for g in G:
        (ga, da), (gb, db) = g[a], g[b]
        if ga is None or gb is None or da < DP_MIN or db < DP_MIN: continue
        t += 1; m += ga == gb
    pairs.append((samples[a], samples[b], t, m / t if t else float("nan")))
assert len(pairs) == 253
over = [p for p in pairs if p[2] and p[3] >= CONC_THR]
z = 1.959963985; N = 253; k = len(over); ph = k / N
ub = (ph + z*z/(2*N) + z*math.sqrt(ph*(1-ph)/N + z*z/(4*N*N))) / (1 + z*z/N)
cs = sorted(p[3] for p in pairs if p[2]); mx = max(pairs, key=lambda p: p[3] if p[2] else -1)
out = dict(stats, n_samples=n, H1_callable=len(callable_keys), H1_frac=round(h1, 4), H1_PASS=h1 >= H1_SITE_FRAC,
           H2g_genotype_varying=h2g, H2g_frac=round(h2g/len(callable_keys), 4),
           H2a_allele_polymorphic=h2a, H2a_frac=round(h2a/len(callable_keys), 4),
           H2_PASS_both=min(h2g, h2a)/len(callable_keys) >= H2_FRAC,
           H3_max_conc=round(mx[3], 4), H3_max_pair=[mx[0], mx[1]], H3_median_conc=round(cs[len(cs)//2], 4),
           H3_min_sites_per_pair=min(p[2] for p in pairs), H3_over_thr=k, H3_wilson_upper95=round(ub, 4),
           H3_PASS=mx[3] < CONC_THR)
print(json.dumps(out, ensure_ascii=False, indent=1))
(OUT/"s9_recount_verdict.json").write_text(json.dumps(out, ensure_ascii=False, indent=1))
with (OUT/"s9_recount_pairs.tsv").open("w") as fh:
    fh.write("a\tb\tn_sites\tconcordance\n")
    for p in sorted(pairs, key=lambda p: -p[3]): fh.write(f"{p[0]}\t{p[1]}\t{p[2]}\t{p[3]:.6f}\n")
