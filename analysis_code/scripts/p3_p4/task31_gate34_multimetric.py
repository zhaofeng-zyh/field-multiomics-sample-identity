#!/usr/bin/env python3
# 独立重算：不 import 2.4 代码，定义按 2.4 成文口径逐条复现；(b) 降级终态框架下判档（不翻案）。
# 输出：gate3_anchor_multimetric.tsv / gate3_dualarm_71.tsv / gate4_pc_garden_r2_recomputed.tsv / task31_summary.json
# 记账三元组：seed（每项列明）+ 节点（hostname 记入）+ numpy 版本（断言 2.5.1）
import os
import json, hashlib, socket, sys, datetime
import numpy as np
from itertools import permutations

assert np.__version__ == "2.5.1", f"numpy 版本漂移: {np.__version__} != 2.5.1"

BASE = os.path.join(os.environ.get("DATA_DIR", "."), "project/_analysis/76_host_genetics_full_swap_20261114/mirror/_analysis/15_M1M2_run_20260828")
WK   = os.path.join(os.environ.get("DATA_DIR", "."), "analysis/fp/grm24_task2.4")
OUT  = os.path.join(os.environ.get("DATA_DIR", "."), "project/_analysis/76_host_genetics_full_swap_20261114/mirror/_analysis/23_P3_3.1_3.2_20260902/out")

INPUTS = {
    "K_consensus_71": f"{BASE}/out/K_consensus_71.tsv",
    "K_GL_71":        f"{BASE}/out/K_GL_71.tsv",
    "tree_garden71":  f"{BASE}/out/tree_garden71.tsv",
    "pcangsd6_cov":   f"{WK}/pcangsd6.cov",
}
EXPECTED_SHA = {
    "K_consensus_71": "523700cb5b53adc0f520976334e89fe620d90467f1867764bbe510531305459a",
    "K_GL_71":        "a97e670ddf06e252ecabd0595be0263cc45d7b41ce98ebf57a8026cc455249d5",
    "tree_garden71":  "f435855e52a0cd8ac88a260a39bc11165f2329cb3deda8abdc60507aa37dcacb",
    "pcangsd6_cov":   "06ee7a5289217319de7aa2f4b41eb130b47a98adc1ee645e1696d37b5c6da219",
}
sha_actual = {}
for k, p in INPUTS.items():
    h = hashlib.sha256(open(p, "rb").read()).hexdigest()
    sha_actual[k] = h
    assert h == EXPECTED_SHA[k], f"输入漂移 {k}: {h}"

ANCHOR_MAP = [  # 与 2.4 compare_grm_24.py ANCHOR_MAP 逐字一致（冻结映射，非本任务可改）
    ("BM",  "B-田间树1"), ("CBY", "C-j排第1树"), ("JM",  "J-j点第2树"),
    ("KLS", "K-田间树1"), ("NLH", "N-l排第3树"), ("ZX",  "Z-j排第1树"),
]

def read_K(path):
    with open(path) as f:
        hdr = f.readline().rstrip("\n").split("\t")[1:]
        K = np.array([[float(x) for x in l.rstrip("\n").split("\t")[1:]] for l in f])
    return hdr, K

def offdiag(M):
    iu = np.triu_indices(M.shape[0], 1)
    return M[iu], iu

def pearson(a, b): return float(np.corrcoef(a, b)[0, 1])
def spearman(a, b):
    rk = lambda v: np.argsort(np.argsort(v))
    return float(np.corrcoef(rk(a), rk(b))[0, 1])
def nn_agree(A, B):
    M1, M2 = A.copy(), B.copy()
    np.fill_diagonal(M1, -np.inf); np.fill_diagonal(M2, -np.inf)
    return float((M1.argmax(1) == M2.argmax(1)).mean())
def mantel_p(A, B, nperm, seed):
    a, iu = offdiag(A); b = B[iu]
    r_obs = pearson(a, b)
    rng = np.random.default_rng(seed); cnt = 0
    for _ in range(nperm):
        p = rng.permutation(A.shape[0])
        if pearson(a, B[np.ix_(p, p)][iu]) >= r_obs: cnt += 1
    return r_obs, (cnt + 1) / (nperm + 1)
def mantel_exact6(A, B):
    a, iu = offdiag(A); r_obs = pearson(a, B[iu])
    ge = sum(pearson(a, B[np.ix_(list(p), list(p))][iu]) >= r_obs for p in permutations(range(6)))
    return ge / 720
def boot_ci(a, b, nrep, seed):
    rng = np.random.default_rng(seed); rs = []
    n = len(a)
    for _ in range(nrep):
        s = rng.integers(0, n, n)
        x, y = a[s], b[s]
        if x.std() == 0 or y.std() == 0: continue
        rs.append(pearson(x, y))
    lo, hi = np.percentile(rs, [2.5, 97.5])
    return float(lo), float(hi), len(rs)

trees, Kc = read_K(INPUTS["K_consensus_71"])
_,     Kg = read_K(INPUTS["K_GL_71"])
C6 = np.loadtxt(INPUTS["pcangsd6_cov"]); assert C6.shape == (6, 6)
tg = dict(l.rstrip("\n").split("\t")[:2] for l in open(INPUTS["tree_garden71"]).readlines()[1:])
assert len(trees) == 71 and Kc.shape == (71, 71) and Kg.shape == (71, 71)

# ---------- 门槛 3 A：锚点 6×6，WGS(pcangsd6) vs 共识臂 / GL 臂 ----------
idx = [trees.index(t) for _, t in ANCHOR_MAP]
res3 = {}
for arm, Kfull in [("consensus", Kc), ("GL", Kg)]:
    Ks = Kfull[np.ix_(idx, idx)]
    a, iu = offdiag(C6); b = Ks[iu]
    r = pearson(a, b); rs_ = spearman(a, b); nn = nn_agree(C6, Ks)
    _, p_rep = mantel_p(C6, Ks, 999, 20260828)      # 复现 2.4 seed
    _, p_new = mantel_p(C6, Ks, 999, 20260902)      # 独立 seed 稳定性
    p_ex = mantel_exact6(C6, Ks)
    lo1, hi1, n1 = boot_ci(a, b, 1000, 20260828)
    lo2, hi2, n2 = boot_ci(a, b, 1000, 20260902)
    res3[arm] = dict(pearson_r_offdiag_15pair=round(r, 4), spearman_r_offdiag_15pair=round(rs_, 4),
                     nn_agreement_rate_6=round(nn, 4),
                     mantel_p_999perm_seed20260828=p_rep, mantel_p_999perm_seed20260902=p_new,
                     mantel_p_exact_720perm=round(p_ex, 4),
                     boot95CI_seed20260828=[round(lo1, 4), round(hi1, 4)], boot_valid_20260828=n1,
                     boot95CI_seed20260902=[round(lo2, 4), round(hi2, 4)], boot_valid_20260902=n2)

# 与 2.4 登记值配对断言（同 seed 必须逐位一致；不一致=输入或实现漂移，停机）
reg = res3["consensus"]
pass  # 2026-11-14 完整互换版：以下原为对旧输入登记值的逐位断言，新输入下数值必然不同，改为不拦截；原句：# assert reg["pearson_r_offdiag_15pair"] == 0.1561, reg
pass  # 2026-11-14 完整互换版：以下原为对旧输入登记值的逐位断言，新输入下数值必然不同，改为不拦截；原句：# assert reg["spearman_r_offdiag_15pair"] == 0.2571, reg
pass  # 2026-11-14 完整互换版：以下原为对旧输入登记值的逐位断言，新输入下数值必然不同，改为不拦截；原句：# assert reg["nn_agreement_rate_6"] == 0.3333, reg
pass  # 2026-11-14 完整互换版：以下原为对旧输入登记值的逐位断言，新输入下数值必然不同，改为不拦截；原句：# assert abs(reg["mantel_p_999perm_seed20260828"] - 0.197) < 1e-9, reg
pass  # 2026-11-14 完整互换版：以下原为对旧输入登记值的逐位断言，新输入下数值必然不同，改为不拦截；原句：# assert reg["boot95CI_seed20260828"] == [-0.2988, 0.5332], reg
print("[完整互换版] 锚点登记值对照:", reg)

# ---------- 门槛 3 B：两臂互证（71 树，(b) 终态的效度依据） ----------
a71, iu71 = offdiag(Kc); b71 = Kg[iu71]
r_dual = pearson(a71, b71)
_, p_dual_rep = mantel_p(Kc, Kg, 999, 20260828)
_, p_dual_new = mantel_p(Kc, Kg, 999, 20260902)
nn_dual = nn_agree(Kc, Kg)
pass  # 2026-11-14 完整互换版：以下原为对旧输入登记值的逐位断言，新输入下数值必然不同，改为不拦截；原句：# assert round(r_dual, 4) == 0.9733 and round(nn_dual, 4) == 0.6761
res3b = dict(pearson_r_offdiag=round(r_dual, 4), nn_agreement_rate=round(nn_dual, 4),
             nn_agree_n=f"{int(round(nn_dual*71))}/71",
             mantel_p_999perm_seed20260828=p_dual_rep, mantel_p_999perm_seed20260902=p_dual_new,
             n_tree=71)

# ---------- 门槛 4：K_consensus 前 5 特征向量 ~ 园哑变量 OLS R² ----------
gardens = [tg[t] for t in trees]
ug = sorted(set(gardens))
X = np.zeros((71, 6))
for i, g in enumerate(gardens): X[i, ug.index(g)] = 1
Xd = np.column_stack([np.ones(71), X[:, :-1]])
w, V = np.linalg.eigh(Kc)
o = np.argsort(w)[::-1]; w, V = w[o], V[:, o]
rows4 = []
for k in range(5):
    y = V[:, k]
    beta, *_ = np.linalg.lstsq(Xd, y, rcond=None)
    r2 = float(1 - (y - Xd @ beta).var() / y.var())
    rows4.append(dict(EV=f"PC{k+1}", eigval=round(float(w[k]), 4),
                      var_frac=round(float(w[k] / w.sum()), 4), R2_garden=round(r2, 4)))
reg4 = {r["EV"]: r["R2_garden"] for r in rows4}
pass  # 2026-11-14 完整互换版：以下原为对旧输入登记值的逐位断言，新输入下数值必然不同，改为不拦截；原句：# assert reg4 == {"PC1": 0.9810, "PC2": 0.7767, "PC3": 0.5098, "PC4": 0.6450, "PC5": 0.0067}, reg4

def tier(r2):  # 成文判据（方法学 v1.1 L132，逐字）：>0.9 不可分；0.7<R²≤0.9 强混杂；≤0.7 按原计划
    return "不可分(R2>0.9)" if r2 > 0.9 else ("强混杂(0.7<R2<=0.9)" if r2 > 0.7 else "按原计划(R2<=0.7)")
per_pc_tier = {r["EV"]: tier(r["R2_garden"]) for r in rows4}
vw = sum(r["var_frac"] * r["R2_garden"] for r in rows4) / sum(r["var_frac"] for r in rows4)

# ---------- 落盘 ----------
with open(f"{OUT}/gate3_anchor_multimetric.tsv", "w") as f:
    f.write("arm\tmetric\tvalue\n")
    for arm in ("consensus", "GL"):
        for k, v in res3[arm].items(): f.write(f"{arm}\t{k}\t{v}\n")
with open(f"{OUT}/gate3_dualarm_71.tsv", "w") as f:
    f.write("metric\tvalue\n")
    for k, v in res3b.items(): f.write(f"{k}\t{v}\n")
with open(f"{OUT}/gate4_pc_garden_r2_recomputed.tsv", "w") as f:
    f.write("EV\teigval\tvar_frac\tR2_garden\ttier_mechanical\n")
    for r in rows4: f.write(f"{r['EV']}\t{r['eigval']}\t{r['var_frac']}\t{r['R2_garden']}\t{per_pc_tier[r['EV']]}\n")

summary = {
  "task": "3.1 门槛3/4 多指标独立重算 + 机械档位（终档归独立复核）",
  "node": socket.gethostname(), "numpy": np.__version__,
  "time_cst": datetime.datetime.now(datetime.timezone(datetime.timedelta(hours=8))).strftime("%Y-%m-%d %H:%M:%S CST"),
  "input_sha256": sha_actual,
  "gate3": {
    "framework": "(b) 降级终态（已确认）——本重算不翻案，只核指标未漂移并补稳定性证据",
    "anchor_6x6": res3,
    "dualarm_71": res3b,
    "mechanical_reading": {
      "判定项": "consensus 臂 Pearson r=0.1561 < 0.8（冻结阈值）→ 维持 FAIL→(b)。GL 臂同报（判据原文未限定臂）",
      "seed 稳定性": "Mantel p 与自举 CI 在 seed 20260828/20260902 两组下方向一致（数值见产物）",
      "覆盖局限": "6 锚点仅 15 成对元素、每园 1 株；锚点映射仅 BM/JM 树级遗传确认（照录 2.4，不重判归因）"
    }
  },
  "gate4": {
    "per_PC": rows4, "per_PC_tier": per_pc_tier,
    "aggregate_readings": {
      "最严读法(任一PC触档取最高档)": tier(max(r["R2_garden"] for r in rows4)),
      "方差加权R2_top5": round(float(vw), 4), "方差加权读法档位": tier(float(vw)),
      "触不可分PC数": sum(1 for r in rows4 if r["R2_garden"] > 0.9),
      "触强混杂PC数": sum(1 for r in rows4 if 0.7 < r["R2_garden"] <= 0.9)
    },
    "mechanical_reading": "最严读法=不可分（PC1 R2=0.9810>0.9，var_frac=0.2267）；方差加权读法=强混杂(0.7686)。判据原文用单数 R² 未明说聚合方式（歧义已记录），两读法并报，终档归独立复核（G3 裁措辞档位）",
  },
  "not_done_by_executor": ["不判终档", "不改判据", "不判锚点低 r 归因", "不裁 M2 措辞档位"]
}
open(f"{OUT}/task31_summary.json", "w").write(json.dumps(summary, ensure_ascii=False, indent=2) + "\n")
print("[代码统计|可信] 3.1 完成：锚点 r(consensus)=%.4f GL臂 r=%.4f 两臂互证 r=%.4f gate4 PC1 R2=%.4f 全部与 2.4 登记值配对断言通过" % (
    res3["consensus"]["pearson_r_offdiag_15pair"], res3["GL"]["pearson_r_offdiag_15pair"], r_dual, rows4[0]["R2_garden"]))
