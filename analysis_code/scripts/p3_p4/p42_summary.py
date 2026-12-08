#!/usr/bin/env python3
# 汇总内容：
#  A) 方差分解格（主口径=P3 directREML 臂 vs A2..A6）：prop_g Pearson/Spearman、q<0.05 集合 Jaccard、
#     族中位 prop_g、Y9 合并占比与触发翻转、探索性候选存在性翻转
#  B) PCoA 轴跨格 Procrustes（先对齐再比，轴符号任意；共同样本）
#  C) 4.1 预测臂一致性（main28 vs bl12_29/dropN23/pseudo28）：per-module r_agg 相关、机械判读翻转
import json, math, os, socket, datetime, hashlib
import numpy as np

P=os.path.join(os.environ.get("DATA_DIR", "."), "project/_analysis/24_P4_4.1_4.2_20260902")
P3=os.path.join(os.environ.get("DATA_DIR", "."), "project/_analysis/23_P3_3.1_3.2_20260902/out")
O=f"{P}/out/p42"
def sha(p):
    h=hashlib.sha256()
    with open(p,'rb') as f:
        for ch in iter(lambda:f.read(1<<20),b''): h.update(ch)
    return h.hexdigest()

def read_tsv(p):
    rows=[l.rstrip("\n").split("\t") for l in open(p)]
    hdr=rows[0]
    return [dict(zip(hdr,r)) for r in rows[1:]]

def fl(x):
    try: return float(x)
    except: return math.nan

def pearson(a,b):
    a=np.asarray(a); b=np.asarray(b)
    m=~(np.isnan(a)|np.isnan(b)); a,b=a[m],b[m]
    if len(a)<3 or a.std()==0 or b.std()==0: return math.nan, len(a)
    return float(np.corrcoef(a,b)[0,1]), len(a)
def spearman(a,b):
    a=np.asarray(a); b=np.asarray(b)
    m=~(np.isnan(a)|np.isnan(b)); a,b=a[m],b[m]
    if len(a)<3: return math.nan
    ra=np.argsort(np.argsort(a)).astype(float); rb=np.argsort(np.argsort(b)).astype(float)
    # 平局用平均秩
    def rk(x):
        o=np.argsort(x); r=np.empty(len(x)); sx=x[o]; i=0
        while i<len(x):
            j=i
            while j+1<len(x) and sx[j+1]==sx[i]: j+=1
            r[o[i:j+1]]=(i+j)/2.0; i=j+1
        return r
    return float(np.corrcoef(rk(a),rk(b))[0,1])

# ---------- A) 方差分解格 ----------
main = read_tsv(f"{P3}/varcomp_directREML_arm.tsv")
main_by = {r["feature"]:r for r in main}
def fam_summ(rows):
    out={}
    for famv in ("genus_clr","pcoa","diversity"):
        rs=[r for r in rows if r["family"]==famv]
        if not rs: continue
        n=len(rs)
        y9=sum(1 for r in rs if (r["ok"]!="TRUE") or r["edge_u"]=="TRUE" or r.get("uninformative")=="TRUE")
        q05=sum(1 for r in rs if not math.isnan(fl(r["q_BH_family"])) and fl(r["q_BH_family"])<0.05)
        med=float(np.nanmedian([fl(r["prop_g"]) for r in rs if r["ok"]=="TRUE"])) if any(r["ok"]=="TRUE" for r in rs) else math.nan
        out[famv]={"n":n,"Y9_ratio":round(y9/n,4),"Y9_trigger":y9/n>0.5,"q05":q05,"q05_exists":q05>0,"median_prop_g":round(med,4)}
    return out
main_fam = fam_summ(main)

cells=["A2_pc","A3_bc","A4_dropN_mr","A5_dropN_pc","A6_dropN_bc"]
cell_desc={"A2_pc":"含N·Aitchison·伪计数","A3_bc":"含N·Bray-Curtis(零值法不适用)","A4_dropN_mr":"去N·Aitchison·MR",
 "A5_dropN_pc":"去N·Aitchison·伪计数","A6_dropN_bc":"去N·Bray-Curtis(零值法不适用)"}
grid=[]
for c in cells:
    rows=read_tsv(f"{O}/varcomp_{c}.tsv")
    fam=fam_summ(rows)
    common=[r["feature"] for r in rows if r["feature"] in main_by and r["family"]!="pcoa"]  # pcoa 轴不逐名对比（轴不一一对应），走 Procrustes
    a=[fl(main_by[f]["prop_g"]) for f in common]; b=[fl({r["feature"]:r for r in rows}[f]["prop_g"]) for f in common]
    pr,nn=pearson(a,b); sp=spearman(a,b)
    qm=set(f for f in common if not math.isnan(fl(main_by[f]["q_BH_family"])) and fl(main_by[f]["q_BH_family"])<0.05)
    rby={r["feature"]:r for r in rows}
    qc=set(f for f in common if not math.isnan(fl(rby[f]["q_BH_family"])) and fl(rby[f]["q_BH_family"])<0.05)
    jac = len(qm&qc)/len(qm|qc) if (qm|qc) else math.nan
    flips=[]
    for famv,mv in main_fam.items():
        cv=fam.get(famv)
        if cv is None: continue
        if cv["Y9_trigger"]!=mv["Y9_trigger"]: flips.append(f"{famv}:Y9触发 {mv['Y9_trigger']}→{cv['Y9_trigger']}")
        if cv["q05_exists"]!=mv["q05_exists"]: flips.append(f"{famv}:q05存在性 {mv['q05_exists']}→{cv['q05_exists']}")
    grid.append({"cell":c,"desc":cell_desc[c],"n_features":len(rows),
      "prop_g_pearson_vs_main":None if math.isnan(pr) else round(pr,4),
      "prop_g_spearman_vs_main":None if math.isnan(sp) else round(sp,4),
      "n_common_nonpcoa":nn,"q05_jaccard_vs_main":None if math.isnan(jac) else round(jac,4),
      "q05_main_only":len(qm-qc),"q05_cell_only":len(qc-qm),"family_summary":fam,"flips":flips})

# ---------- B) PCoA 轴 Procrustes（含符号/旋转对齐） ----------
def read_scores(fp, prefix="pcoa_axis"):
    rows=read_tsv(fp)
    hdr=[k for k in rows[0].keys() if k.startswith(prefix)]
    hdr=sorted(hdr,key=lambda s:int(s.replace(prefix,"")))
    samp=[r["sample"] for r in rows]
    X=np.array([[fl(r[k]) for k in hdr] for r in rows])
    return samp,X
def procrustes(X,Y,nperm=999,seed=20260902):
    # 对称 Procrustes：中心化+单位化+SVD 旋转；返回 m2 与相关 sqrt(1-m2)；置换 p（行置换 Y）
    def prep(Z):
        Z=Z-Z.mean(0); return Z/np.sqrt((Z**2).sum())
    A=prep(X); B=prep(Y)
    def m2(A,B):
        s=np.linalg.svd(A.T@B, compute_uv=False)
        return 1-(s.sum())**2
    m=m2(A,B); rng=np.random.default_rng(seed); cnt=0
    for _ in range(nperm):
        idx=rng.permutation(len(B))
        if m2(A,B[idx])<=m: cnt+=1
    return m, math.sqrt(max(0,1-m)), (cnt+1)/(nperm+1)
main_s, main_X = read_scores(f"{P3}/features_90.tsv")
proc=[]
for c in cells:
    s,X=read_scores(f"{O}/features_{c}.tsv")
    common=[x for x in main_s if x in s]
    ia=[main_s.index(x) for x in common]; ib=[s.index(x) for x in common]
    m2v,corr,pp=procrustes(main_X[ia],X[ib])
    proc.append({"cell":c,"n_common_samples":len(common),"procrustes_m2":round(m2v,4),
                 "procrustes_corr":round(corr,4),"perm_p_999_seed20260902":round(pp,4)})

# ---------- C) 预测臂一致性（4.1） ----------
def read_metrics(arm):
    return read_tsv(f"{P}/out/p41/metrics_{arm}.tsv")
def read_wil(arm):
    return read_tsv(f"{P}/out/p41/wilcoxon_{arm}.tsv")
mm=read_metrics("main28"); mw=read_wil("main28")
pred=[]
for arm in ["bl12_29","dropN23","pseudo28"]:
    am=read_metrics(arm); aw=read_wil(arm)
    rows=[]
    for ev in ("E1","E2"):
        for mo in ("gGBLUP","metagBLUP","joint_BGLR","garden_batch","batch_only","null","garden_only"):
            a=[fl(r["r_agg"]) for r in mm if r["eval"]==ev and r["model"]==mo]
            b=[fl(r["r_agg"]) for r in am if r["eval"]==ev and r["model"]==mo]
            if not a or not b or len(a)!=len(b): continue
            pr,nn=pearson(a,b)
            rows.append({"eval":ev,"model":mo,"r_agg_pearson":None if math.isnan(pr) else round(pr,3),"n_modules":nn})
    flips=[]
    for ev in ("E1","E2"):
        for mo in ("gGBLUP","metagBLUP","joint_BGLR"):
            wmain=[r for r in mw if r["eval"]==ev and r["model"]==mo and r["modules"]=="1-10"]
            warm =[r for r in aw if r["eval"]==ev and r["model"]==mo and r["modules"]=="1-10"]
            if not wmain or not warm: continue
            em = fl(wmain[0]["median_dr"])>0 and fl(wmain[0]["p_wilcox_r"])<0.05
            ea = fl(warm[0]["median_dr"])>0 and fl(warm[0]["p_wilcox_r"])<0.05
            if em!=ea: flips.append(f"{ev}/{mo}: exceeds {em}→{ea} (main dr={fl(wmain[0]['median_dr']):.3f} p={fl(wmain[0]['p_wilcox_r']):.3g}; arm dr={fl(warm[0]['median_dr']):.3f} p={fl(warm[0]['p_wilcox_r']):.3g})"
                )
    pred.append({"arm":arm,"per_model_r_agg_pearson":rows,"mechanical_flips":flips})

out={"node":socket.gethostname(),"numpy":np.__version__,
 "time_cst":datetime.datetime.now(datetime.timezone(datetime.timedelta(hours=8))).strftime("%F %T CST"),
 "main_cell":"P3 directREML 臂（含N·Aitchison·MR），文件 varcomp_directREML_arm.tsv sha256="+sha(f"{P3}/varcomp_directREML_arm.tsv")[:12],
 "main_family_summary":main_fam,
 "grid_varcomp":grid, "procrustes_pcoa":proc, "prediction_arms":pred,
 "bc_zero_note":"BC 在含零相对丰度上直接计算，两种零值法在 BC 格无差异（合并声明，非漏跑）",
 "wording":"Y9 已触发+门槛4强混杂：本汇总一切 q<0.05/exceeds 均为探索性候选口径"}
json.dump(out, open(f"{O}/sensitivity_summary.json","w"), ensure_ascii=False, indent=1)

# 扁平网格表
with open(f"{O}/sensitivity_grid.tsv","w") as f:
    f.write("cell\tdesc\tprop_g_pearson\tprop_g_spearman\tq05_jaccard\tgenus_Y9\tpcoa_Y9\tdiv_Y9\tgenus_q05\tpcoa_q05\tdiv_q05\tflips\n")
    for g in grid:
        fs=g["family_summary"]
        f.write("\t".join(str(x) for x in [g["cell"],g["desc"],g["prop_g_pearson_vs_main"],g["prop_g_spearman_vs_main"],
          g["q05_jaccard_vs_main"],
          fs.get("genus_clr",{}).get("Y9_ratio","NA"),fs.get("pcoa",{}).get("Y9_ratio","NA"),fs.get("diversity",{}).get("Y9_ratio","NA"),
          fs.get("genus_clr",{}).get("q05","NA"),fs.get("pcoa",{}).get("q05","NA"),fs.get("diversity",{}).get("q05","NA"),
          ";".join(g["flips"]) if g["flips"] else "无"])+"\n")
nf=sum(len(g["flips"]) for g in grid); npf=sum(len(p["mechanical_flips"]) for p in pred)
print(f"[代码统计|可信] 4.2 汇总：方差分解格 {len(grid)} 格（二元主结论翻转 {nf} 处）；Procrustes {len(proc)} 格；预测臂 {len(pred)} 臂（机械判读翻转 {npf} 处）")
