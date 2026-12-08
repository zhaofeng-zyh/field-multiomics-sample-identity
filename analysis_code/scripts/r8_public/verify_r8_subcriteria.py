#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""独立复算 R8 阈值敏感性摘要中的三组数字（生成者≠复核者，见说明）。
复算对象：
  ① 各档错标候选数与同物异名对数（应 = 10/21, 7/7, 0/7）
  ② 嵌套性（stringent ⊆ main ⊆ lenient）
  ③ 子判据单独通过数：本组<0.80 的 run 数、他组>0.95 的 run 数、可判 run 总数
  ④ 七个 main 候选各自在最严档被哪一侧卡住，及与阈值的差
本脚本【不复用】r8_analyze_v2.py 的代码，独立重实现，以免继承同一 bug。
"""
import os
import csv, collections, statistics, pathlib, json, sys

W = pathlib.Path(os.path.join(os.environ.get("DATA_DIR", "."), "project/_analysis/21_R8_public_replication_20260829"))
r2g = {r["run"]: r["germplasm"] for r in csv.DictReader((W/"list/run2germplasm.tsv").open(), delimiter="\t")}
conc = {}
n_pairs_read = 0
for line in (W/"out/r8_pair_concordance.tsv").open():
    f = line.rstrip("\n").split("\t")
    if f[0] == "run_a":
        continue
    n_pairs_read += 1
    if int(f[6]) < 100:
        continue
    conc[(f[0], f[1])] = float(f[5]); conc[(f[1], f[0])] = float(f[5])

groups = collections.defaultdict(list)
for r, g in r2g.items():
    groups[g].append(r)

rows = []
for r in sorted(r2g):
    g = r2g[r]
    ins = [conc[(r, o)] for o in groups[g] if o != r and (r, o) in conc]
    if not ins:
        continue
    ci = statistics.mean(ins)
    bg, bv = None, -1.0
    for og, mem in groups.items():
        if og == g:
            continue
        vs = [conc[(r, m)] for m in mem if (r, m) in conc]
        if vs:
            mv = statistics.mean(vs)
            if mv > bv:
                bv, bg = mv, og
    rows.append((r, g, ci, bg, bv))

def flagset(LO, HI):
    return sorted(x[0] for x in rows if x[2] < LO and x[4] > HI and (x[4]-x[2]) > 0.10)

def synpairs(HI):
    out = []
    gl = sorted(groups)
    for i, g1 in enumerate(gl):
        for g2 in gl[i+1:]:
            vs = [conc[(a, b)] for a in groups[g1] for b in groups[g2] if (a, b) in conc]
            if len(vs) >= 7 and min(vs) > HI:
                out.append((g1, g2))
    return sorted(out)

res = {"n_pairs_in_file": n_pairs_read, "n_decidable_runs": len(rows), "tiers": {}}
tiers = {"lenient": (0.90, 0.90), "main": (0.85, 0.93), "stringent": (0.80, 0.95)}
for name, (LO, HI) in tiers.items():
    fs = flagset(LO, HI); sp = synpairs(HI)
    res["tiers"][name] = {"LO": LO, "HI": HI, "n_mislabel": len(fs), "runs": fs,
                          "n_synonym_pairs": len(sp)}

L, M, S = (set(res["tiers"][t]["runs"]) for t in ("lenient", "main", "stringent"))
res["nesting"] = {"stringent_minus_main": sorted(S - M), "main_minus_lenient": sorted(M - L),
                  "nested_ok": not (S - M) and not (M - L)}
res["synonym_main_eq_stringent"] = synpairs(0.93) == synpairs(0.95)

# 子判据单独通过数
res["subcriteria_alone"] = {
    "own_group_below_0.80": sum(1 for x in rows if x[2] < 0.80),
    "other_group_above_0.95": sum(1 for x in rows if x[4] > 0.95),
}
# 七个 main 候选在最严档被哪侧卡住
diag = []
for r, g, ci, bg, bv in sorted(rows, key=lambda x: x[2]):
    if r in M:
        blocked = []
        if not ci < 0.80: blocked.append("own(>=0.80)")
        if not bv > 0.95: blocked.append("other(<=0.95)")
        diag.append({"run": r, "own": round(ci, 3), "best_other": round(bv, 3),
                     "blocked_by": blocked, "gap_other_to_0.95": round(0.95-bv, 4)})
res["stringent_block_diagnosis"] = diag
res["n_blocked_other_side"] = sum(1 for d in diag if d["blocked_by"] == ["other(<=0.95)"])
res["n_blocked_own_side"] = sum(1 for d in diag if d["blocked_by"] == ["own(>=0.80)"])
print(json.dumps(res, ensure_ascii=False, indent=1))
