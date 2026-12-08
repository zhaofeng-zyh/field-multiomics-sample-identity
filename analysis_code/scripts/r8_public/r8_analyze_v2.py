#!/usr/bin/env python3
"""R8 v2：区分【错标】与【同物异名】两类身份异常（探索性口径）。
- 错标签名: run 与本组一致率低、与某他组高、且该他组内部自洽（M1 主数据集 BL3/KL9 同款三角判定）
- 同物异名签名: 两组间 9 对（3×3）全部高（整组×整组同源，公共种质库常见）
"""
import csv,collections,statistics,pathlib
import os
LO=float(os.environ.get("THR_LO","0.85")); HI=float(os.environ.get("THR_HI","0.93"))
W=pathlib.Path(os.path.join(os.environ.get("DATA_DIR", "."), "project/_analysis/21_R8_public_replication_20260829"))
r2g={}
for r in csv.DictReader((W/"list/run2germplasm.tsv").open(),delimiter="\t"): r2g[r["run"]]=r["germplasm"]
conc={}
for line in (W/"out/r8_pair_concordance.tsv").open():
    f=line.rstrip("\n").split("\t")
    if f[0]=="run_a": continue
    a,b,c,ns=f[0],f[1],float(f[5]),int(f[6])
    if ns<100: continue
    conc[(a,b)]=c; conc[(b,a)]=c
runs=sorted(r2g)
groups=collections.defaultdict(list)
for r,g in r2g.items(): groups[g].append(r)
# 每 run：本组均值 / 最佳他组
SAME_MED=0.9824; DIFF_MED=0.7870
rows=[]
for r in runs:
    g=r2g[r]
    ins=[conc[(r,o)] for o in groups[g] if o!=r and (r,o) in conc]
    if not ins: continue
    conc_in=statistics.mean(ins)
    best_g,best_v=None,-1
    for og,members in groups.items():
        if og==g: continue
        vs=[conc[(r,m)] for m in members if (r,m) in conc]
        if vs and statistics.mean(vs)>best_v: best_v,best_g=statistics.mean(vs),og
    rows.append((r,g,conc_in,best_g,best_v))
# 错标候选：in 低于异组中位+0.05 且 best_out 高于同组中位-0.05 且差 >0.1
mis=[x for x in rows if x[2]<LO and x[4]>HI and (x[4]-x[2])>0.10]
print(f"[代码统计|可信] 可判 run={len(rows)}")
print(f"\n【错标候选】run 与本组低(<0.85)且与某他组高(>0.93)：{len(mis)} 个")
for r,g,ci,bg,bv in sorted(mis,key=lambda x:x[2]):
    # 他组内部自洽性
    bs=[conc[(m,n)] for i,m in enumerate(groups[bg]) for n in groups[bg][i+1:] if (m,n) in conc]
    coh=statistics.mean(bs) if bs else float('nan')
    print(f"  {r}: 本组{g}={ci:.3f} → 他组{bg}={bv:.3f}(该组内自洽={coh:.3f})")
# 同物异名候选：两组 9 对全部 >0.93
syn=set()
gl=sorted(groups)
for i,g1 in enumerate(gl):
    for g2 in gl[i+1:]:
        vs=[conc[(a,b)] for a in groups[g1] for b in groups[g2] if (a,b) in conc]
        if len(vs)>=7 and min(vs)>HI: syn.add((g1,g2,statistics.mean(vs)))
print(f"\n【同物异名候选】两组间全部对>0.93：{len(syn)} 对")
for g1,g2,m in sorted(syn,key=lambda x:-x[2]): print(f"  {g1} ≈ {g2} (组间均值={m:.3f})")
# 组内彻底紊乱（三对全<0.85 且无明确他组归属）= 低质量/不可判
chaos=[g for g in groups if all(conc.get((a,b),1)<0.85 for i,a in enumerate(groups[g]) for b in groups[g][i+1:] if (a,b) in conc) and g not in [x[1] for x in mis]]
print(f"\n【组内全紊乱且无归属】{len(chaos)} 组（浅数据噪声或组内混样，探索性口径下单列不判）")
print(" ",", ".join(sorted(chaos)[:10]))
