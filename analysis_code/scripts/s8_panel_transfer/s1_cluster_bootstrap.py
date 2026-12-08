#!/usr/bin/env python3
"""M5 回应：253 个配对来自 23 个个体，非独立。
预注册的 Wilson 上界保留（它是冻结判据），另加【事后敏感性分析·非预注册】：
个体层级 cluster bootstrap，把依赖计入不确定性。"""
import os
import csv, math, random, json, pathlib, itertools, collections

D = pathlib.Path(os.path.join(os.environ.get("DATA_DIR", "."), "project/_analysis/48_S1_panel_transferability_20260905"))
THR, B, SEED = 0.93, 20000, 20260906

rows = list(csv.DictReader(open(D / "out" / "s1_pairs_full.tsv"), delimiter='\t'))
conc = {}
inds = set()
for r in rows:
    a, b, c = r['a'], r['b'], float(r['concordance'])
    conc[frozenset((a, b))] = c
    inds |= {a, b}
inds = sorted(inds)
n, npair = len(inds), len(rows)
assert n == 23 and npair == 253, f"FAIL n={n} pairs={npair}"

over = [k for k, v in conc.items() if v >= THR]
involved = collections.Counter(i for k in over for i in k)
disjoint = all(c == 1 for c in involved.values())
k_obs = len(over)

# 预注册口径：独立 Bernoulli 的 Wilson 95% 上界
z = 1.959963985
ph = k_obs / npair; den = 1 + z*z/npair
wilson_hi = (ph + z*z/(2*npair) + z*math.sqrt(ph*(1-ph)/npair + z*z/(4*npair*npair))) / den

# 事后敏感性：个体层级 cluster bootstrap（同一个体被抽中两次时其自身配对无观测值，跳过）
rng = random.Random(SEED)
props = []
for _ in range(B):
    samp = [rng.choice(inds) for _ in range(n)]
    hit = tot = 0
    for i, j in itertools.combinations(range(n), 2):
        a, b = samp[i], samp[j]
        if a == b: continue
        c = conc.get(frozenset((a, b)))
        if c is None: continue
        tot += 1; hit += (c >= THR)
    if tot: props.append(hit / tot)
props.sort()
q = lambda p: props[min(len(props) - 1, int(p * len(props)))]
out = {
 "n_individuals": n, "n_pairs": npair, "threshold": THR, "k_over": k_obs,
 "individuals_involved_in_over": len(involved), "over_pairs_disjoint": disjoint,
 "prereg_wilson_upper95": round(wilson_hi, 4),
 "cluster_bootstrap_B": B, "cluster_bootstrap_median": round(q(0.5), 4),
 "cluster_bootstrap_upper95": round(q(0.95), 4),
 "cluster_bootstrap_upper975": round(q(0.975), 4),
}
print(json.dumps(out, ensure_ascii=False, indent=1))
(D / "out" / "s1_cluster_bootstrap.json").write_text(json.dumps(out, ensure_ascii=False, indent=1))
print(f"[S1-M5] 超阈配对两两不相交: {disjoint}（涉及 {len(involved)} 个体，各出现 1 次）")
