#!/usr/bin/env python3
"""S1 判据计算。判据取自冻结预注册 PREREG_S1_..._v1.md，不得在此处修改。"""
import os
import sys, math, itertools, pathlib, json
D = pathlib.Path(os.path.join(os.environ.get("DATA_DIR", "."), "project/_analysis/48_S1_panel_transferability_20260905"))
TAG = sys.argv[1] if len(sys.argv) > 1 else "full"
DP_MIN, H1_SITE_FRAC, H1_IND_FRAC, H2_FRAC, CONC_THR = 6, 0.80, 0.90, 0.50, 0.93
N_PANEL = 5985

samples = [l.strip() for l in (D/"out"/f"samples_{TAG}.txt").read_text().split("\n") if l.strip()]
n = len(samples)
assert n == 23, f"样本数 {n} != 23"
rows = [l.split("\t") for l in (D/"out"/f"gtdp_{TAG}.tsv").read_text().rstrip("\n").split("\n") if l]
print(f"[S1] 样本={n}  VCF位点={len(rows)}  panel位点={N_PANEL}")

def parse(cell):
    gt, _, dp = cell.partition(":")
    try: dp = int(dp)
    except ValueError: dp = 0
    if gt in ("./.", ".|.", "."): return None, dp
    a = sorted(gt.replace("|", "/").split("/"))
    return "/".join(a), dp

G = [[parse(c) for c in r[2:]] for r in rows]
assert all(len(g) == n for g in G), "列数不齐"

# H1 可迁移性
site_ok = [sum(1 for gt, dp in g if dp >= DP_MIN) for g in G]
n_site_pass = sum(1 for k in site_ok if k >= math.ceil(H1_IND_FRAC * n))
h1_frac = n_site_pass / N_PANEL
H1 = h1_frac >= H1_SITE_FRAC

# H2 多态保持（在可判型位点上）
callable_idx = [i for i, k in enumerate(site_ok) if k >= math.ceil(H1_IND_FRAC * n)]
poly = 0
for i in callable_idx:
    gts = {gt for gt, dp in G[i] if gt is not None and dp >= DP_MIN}
    if len(gts) > 1: poly += 1
h2_frac = poly / len(callable_idx) if callable_idx else 0.0
H2 = h2_frac >= H2_FRAC

# H3 特异度：253 个配对的基因型一致性
pairs, mx, mxp = [], -1.0, None
for a, b in itertools.combinations(range(n), 2):
    m = t = 0
    for g in G:
        ga, da = g[a]; gb, db = g[b]
        if ga is None or gb is None or da < DP_MIN or db < DP_MIN: continue
        t += 1; m += (ga == gb)
    c = m / t if t else float("nan")
    pairs.append((samples[a], samples[b], t, c))
    if t and c > mx: mx, mxp = c, (samples[a], samples[b])
assert len(pairs) == n * (n - 1) // 2 == 253, f"配对数 {len(pairs)}"
over = [p for p in pairs if p[2] and p[3] >= CONC_THR]
k, N = len(over), len(pairs)
z = 1.959963985
ph = k / N; den = 1 + z*z/N
ub = (ph + z*z/(2*N) + z*math.sqrt(ph*(1-ph)/N + z*z/(4*N*N))) / den
H3 = mx < CONC_THR

concs = sorted(p[3] for p in pairs if p[2])
med = concs[len(concs)//2]
out = {
 "n_samples": n, "n_vcf_sites": len(rows),
 "H1_site_pass": n_site_pass, "H1_frac": round(h1_frac, 4), "H1_PASS": H1,
 "H2_polymorphic": poly, "H2_of_callable": len(callable_idx), "H2_frac": round(h2_frac, 4), "H2_PASS": H2,
 "H3_pairs": N, "H3_max_conc": round(mx, 4), "H3_max_pair": mxp,
 "H3_median_conc": round(med, 4), "H3_over_thr": k,
 "H3_false_match_wilson_upper95": round(ub, 4), "H3_PASS": H3,
}
print(json.dumps(out, ensure_ascii=False, indent=1))
(D/"out"/f"s1_verdict_{TAG}.json").write_text(json.dumps(out, ensure_ascii=False, indent=1))
with (D/"out"/f"s1_pairs_{TAG}.tsv").open("w") as fh:
    fh.write("a\tb\tn_sites\tconcordance\n")
    for a, b, t, c in sorted(pairs, key=lambda p: -(p[3] if p[2] else -1)):
        fh.write(f"{a}\t{b}\t{t}\t{c:.6f}\n")
print(f"[S1] 判据: H1={'PASS' if H1 else 'FAIL'} H2={'PASS' if H2 else 'FAIL'} H3={'PASS' if H3 else 'FAIL'}")
