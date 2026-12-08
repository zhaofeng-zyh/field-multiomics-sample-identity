#!/usr/bin/env python3
# 指纹重建 v2 分析层：从干净 RNA 指纹(5985位点×165样)独立重derive gN、验跨组织、复核9异常+CR8、出每样QC。
# 落 data2 实盘。只读 gtcheck + 冻结表 v5;不改任何数据。
import os
import csv, re, collections, sys
FP=os.path.join(os.environ.get("DATA_DIR", "."), "analysis/fp/"); O=FP+"out_v2/"
FT=os.path.join(os.environ.get("DATA_DIR", "."), "metadata/冻结映射表_canonical_v5_20260718.csv")

# ---- 冻结表 v5 ----
meta={}
with open(FT, encoding="utf-8-sig") as fh:
    r=csv.reader(fh); h=next(r)
    idx={n:i for i,c in enumerate(h) for n in ["原始样本ID","园","遗传分量ID","组织","第一手田间树_20260716","纳排状态"] if c.strip('"')==n}
    for row in r:
        sid=row[idx["原始样本ID"]].strip('"')
        meta[sid]=dict(garden=row[idx["园"]].strip('"'), gN=row[idx["遗传分量ID"]].strip('"'),
                       tissue=row[idx["组织"]].strip('"'), tree=row[idx["第一手田间树_20260716"]].strip('"'),
                       status=row[idx["纳排状态"]].strip('"'))

# ---- gtcheck: 一致度 = 匹配/比较（对称）----
conc={}; nsite={}
with open(O+"gtcheck.txt") as fh:
    for line in fh:
        if not line.startswith("DCv2"): continue
        p=line.split("\t"); a,b=p[1],p[2]; comp=int(p[5]); match=int(p[6])
        c=match/comp if comp>0 else 0
        conc[(a,b)]=c; conc[(b,a)]=c; nsite[(a,b)]=comp; nsite[(b,a)]=comp
samples=sorted(set([k[0] for k in conc]))

# ---- 每样 call-rate（从 PSC）----
callrate={}
try:
    for line in open(O+"per_sample_stats.txt"):
        if line.startswith("PSC"):
            p=line.split("\t"); s=p[2]; nref=int(p[3]); nalt=int(p[4]); nhet=int(p[5]); nmiss=int(p[13])
            tot=nref+nalt+nhet+nmiss; callrate[s]=(tot-nmiss)/tot if tot else 0
except Exception as e: pass

# ---- 每样最佳/次优匹配 + 余量 ----
MINSITE=1000
def best2(s):
    others=[(t,conc[(s,t)]) for t in samples if t!=s and (s,t) in conc and nsite.get((s,t),0)>=MINSITE]
    others.sort(key=lambda x:-x[1])
    while len(others)<2: others.append(("",0.0))
    return others[:2]

# ---- 重derive 簇（阈值 0.88 连通分量）----
TH=0.88
parent={s:s for s in samples}
def find(x):
    while parent[x]!=x: parent[x]=parent[parent[x]]; x=parent[x]
    return x
for (a,b),c in conc.items():
    if c>=TH and nsite.get((a,b),0)>=500: parent[find(a)]=find(b)
cluster=collections.defaultdict(list)
for s in samples: cluster[find(s)].append(s)
clid={s:i for i,(_,g) in enumerate(sorted(cluster.items())) for s in g}

# ---- gN 验证:同 frozen-gN 是否落同一新簇 ----
gN_groups=collections.defaultdict(list)
for s in samples:
    if s in meta and meta[s]["gN"] and not meta[s]["gN"].startswith("NA") and "待" not in meta[s]["gN"]:
        gN_groups[meta[s]["gN"]].append(s)
gN_ok=gN_split=0; split_detail=[]
for gN,ss in gN_groups.items():
    cids=set(clid[s] for s in ss if s in clid)
    if len(cids)==1: gN_ok+=1
    else: gN_split+=1; split_detail.append((gN,ss,[clid[s] for s in ss]))

# ---- 跨组织有效性:每树 叶↔根 一致度 ----
tree_pairs=collections.defaultdict(lambda: {"叶":[], "根":[]})
for s in samples:
    if s in meta and meta[s]["tree"] and meta[s]["tissue"] in ("叶","根"):
        tree_pairs[(meta[s]["garden"],meta[s]["tree"])][meta[s]["tissue"]].append(s)
cross=[]
for (g,t),d in tree_pairs.items():
    if d["叶"] and d["根"]:
        cs=[conc[(l,r)] for l in d["叶"] for r in d["根"] if (l,r) in conc]
        if cs: cross.append((g,t,max(cs),sum(cs)/len(cs),len(d["叶"]),len(d["根"])))

# ---- 复核 9异常 + CR8 ----
focus=["BL3","BL12","KL9","BR12","BR13","BR15","BR18","BR20","BR24","CR8"]

# ==== 输出 ====
with open(O+"per_sample_QC.csv","w",newline='') as fh:
    w=csv.writer(fh); w.writerow(["sample","garden","tissue","tree","frozen_gN","status","call_rate","best_match","best_conc","2nd_match","2nd_conc","margin","new_cluster"])
    for s in samples:
        b=best2(s); m=meta.get(s,{})
        w.writerow([s,m.get("garden",""),m.get("tissue",""),m.get("tree",""),m.get("gN",""),m.get("status",""),
                    f"{callrate.get(s,0):.3f}",b[0][0],f"{b[0][1]:.3f}",b[1][0],f"{b[1][1]:.3f}",f"{b[0][1]-b[1][1]:.3f}",clid.get(s,-1)])

print(f"===== 指纹重建 v2 分析 =====")
print(f"样本 {len(samples)} | 位点 5985 | 阈值 {TH}")
print(f"\n[1] gN 验证(同 frozen-gN 是否落同一新簇): {gN_ok} 组一致 / {gN_split} 组分裂 (共 {gN_ok+gN_split})")
for gN,ss,ci in split_detail[:12]:
    print(f"   分裂 {gN}: {list(zip(ss,ci))}")
print(f"\n[2] 跨组织有效性(叶↔根同树一致度, 共 {len(cross)} 棵有叶+根的树):")
hi=[c for c in cross if c[2]>=TH]; lo=[c for c in cross if c[2]<TH]
print(f"   最高叶-根一致≥{TH}: {len(hi)} 棵 | <{TH}: {len(lo)} 棵")
for g,t,mx,av,nl,nr in sorted(cross,key=lambda x:x[2])[:8]:
    print(f"   低: {g} {t} max={mx:.3f} avg={av:.3f} (叶{nl}根{nr})")
print(f"\n[3] 9异常+CR8 独立复核(最佳匹配是谁, 是否支持冻结表处置):")
for s in focus:
    if s not in samples: print(f"   {s}: 不在指纹样本中"); continue
    b=best2(s); m=meta.get(s,{})
    bm=b[0][0]; bmm=meta.get(bm,{})
    print(f"   {s}({m.get('garden','')}{m.get('tissue','')},frozen {m.get('gN','')},{m.get('status','')}): 最佳={bm}({bmm.get('garden','')}{bmm.get('tissue','')},gN {bmm.get('gN','')}) conc={b[0][1]:.3f} 余量={b[0][1]-b[1][1]:.3f} callrate={callrate.get(s,0):.2f}")
print(f"\n每样 QC → out_v2/per_sample_QC.csv")
