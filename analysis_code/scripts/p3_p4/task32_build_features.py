#!/usr/bin/env python3
#   特征族 = ①属级 CLR 丰度 ②多样性 Shannon/richness ③Aitchison（CLR+Euclidean）PCoA 前 10 轴
#   过滤（预注册 Y12/X3）：流行率 <10% 或最大相对丰度(比例) <1e-5 剔除
#   零值：multiplicative replacement（δ_s=0.5×样本内最小非零比例；主口径。伪计数臂留 4.2）
#   主口径 = CLR/Aitchison（BC 臂留 4.2）；主分析含 N 园（去 N 臂留 4.2）
import os
import json, hashlib, math, socket, datetime, csv
import numpy as np
assert np.__version__=="2.5.1"

P=os.path.join(os.environ.get("DATA_DIR", "."), "project")
OUT=f"{P}/_analysis/23_P3_3.1_3.2_20260902/out"
MRA=f"{P}/_analysis/22_M2_P3_prep_20260902/matrix_RA_90x2054.tsv"
DES=f"{P}/_analysis/15_M1M2_run_20260828/out/design_rhizo90.tsv"
MAN=os.path.join(os.environ.get("DATA_DIR", "."), "sample_ids/_metadata_parsed_20260718/宏基因组manifest.csv")
TAXB=os.path.join(os.environ.get("DATA_DIR", "."), "raw_data/vendor_metagenome/MAG/MAGS.bac120.summary.txt")
TAXA=os.path.join(os.environ.get("DATA_DIR", "."), "raw_data/vendor_metagenome/MAG/MAGS.ar53.summary.txt")

def sha(p): return hashlib.sha256(open(p,'rb').read()).hexdigest()
in_sha={k:sha(v) for k,v in [("matrix_RA",MRA),("design",DES),("manifest",MAN),("tax_bac120",TAXB),("tax_ar53",TAXA)]}
assert in_sha["matrix_RA"].startswith("edbae8ad3239"), in_sha  # 任务书登记前缀

# ---- 读矩阵（percent → 比例 → 样本内再归一） ----
with open(MRA) as f:
    hdr=f.readline().rstrip("\n").split("\t"); samples=hdr[1:]
    bins=[]; M=[]
    for l in f:
        r=l.rstrip("\n").split("\t"); bins.append(r[0]); M.append([float(x) for x in r[1:]])
M=np.array(M)                     # 2054 × 90, percent（不含 unmapped）
assert M.shape==(2054,90) and len(samples)==90 and (M>=0).all()
Pmat=M/100.0
colsum=Pmat.sum(0)
comp=Pmat/colsum                  # 每样本归一到 1（unmapped 已剥离，主口径=已比对群落组成）

# ---- 设计表 + 建库批次（manifest 建库开始日期） ----
des={}
with open(DES) as f:
    next(f)
    for l in f:
        s,t,g=l.rstrip("\n").split("\t"); des[s]=dict(tree=t,garden=g)
man={r['样品名称']:r for r in csv.DictReader(open(MAN))}
missing=[s for s in samples if s not in man]
assert not missing, missing
for s in samples:
    des[s]["batch"]="B"+man[s]['建库开始日期'][:10].replace("-","")
    des[s]["chip"]=man[s]['芯片号']
assert len(des)==90 and len(set(d["tree"] for d in des.values()))==70
# 树内批次恒定性（决定树均值臂 batch 口径）
from collections import defaultdict
tb=defaultdict(set)
for s in samples: tb[des[s]["tree"]].add(des[s]["batch"])
mixed=[t for t,v in tb.items() if len(v)>1]

with open(f"{OUT}/design90_with_batch.tsv","w") as f:
    f.write("sample\ttree\tgarden\tbatch\tchip\n")
    for s in samples:
        d=des[s]; f.write(f"{s}\t{d['tree']}\t{d['garden']}\t{d['batch']}\t{d['chip']}\n")

# ---- 多样性（族2：全 2054 bin 组成，不过滤） ----
rich=(M>0).sum(0)
shan=np.array([-(c[c>0]*np.log(c[c>0])).sum() for c in comp.T])

# ---- bin 过滤（预注册）→ CLR → PCoA 前 10 轴（族3） ----
prev=(M>0).sum(1)/90.0
mx=comp.max(1)
keep=(prev>=0.10)&(mx>=1e-5)
sub=comp[keep]                    # k × 90
sub=sub/sub.sum(0)                # 子组成再闭合
def mult_replace(X):              # 列=样本；multiplicative replacement, δ_s=0.5×样本内最小非零
    Y=X.copy()
    for j in range(X.shape[1]):
        x=Y[:,j]; z=x==0
        if z.any():
            d=0.5*x[x>0].min(); x[z]=d; x[~z]*= (1-z.sum()*d)/x[~z].sum()
        Y[:,j]=x
    return Y
subr=mult_replace(sub)
clr=np.log(subr)-np.log(subr).mean(0)      # k × 90
# PCoA(Euclidean on CLR) = 经典 MDS = 列中心化后 SVD
Z=(clr-clr.mean(1,keepdims=True)).T        # 90 × k, 按特征中心化
U,S,Vt=np.linalg.svd(Z,full_matrices=False)
scores=U*S                                  # 90 × r
evr=(S**2)/(S**2).sum()
ax=scores[:,:10].copy()
for k in range(10):                         # 轴符号固定：|值|最大的样本为正（§PCoA 轴符号任意）
    i=np.abs(ax[:,k]).argmax()
    if ax[i,k]<0: ax[:,k]*=-1

# ---- 属级聚合（族1）：GTDB-Tk 属注释 ----
tax={}
for fp in (TAXB,TAXA):
    for r in csv.DictReader(open(fp),delimiter="\t"):
        tax[r['user_genome']]=r['classification']
gen_of={}
for i,b in enumerate(bins):
    c=tax.get(b,"")
    if c:
        d=dict(p.split("__",1) for p in c.split(";") if "__" in p)
        if d.get("g"): gen_of[i]=d["g"]
n_annot=len(set(gen_of)); genera=sorted(set(gen_of.values()))
G=np.zeros((len(genera),90))
gi={g:k for k,g in enumerate(genera)}
for i,g in gen_of.items(): G[gi[g]]+=comp[i]
assigned_frac=G.sum(0)                       # 每样本可归属比例
gprev=(G>0).sum(1)/90.0; gmx=G.max(1)
gkeep=(gprev>=0.10)&(gmx>=1e-5)
Gs=G[gkeep]; genera_k=[g for g,k0 in zip(genera,gkeep) if k0]
Gs=Gs/Gs.sum(0)
Gr=mult_replace(Gs)
gclr=np.log(Gr)-np.log(Gr).mean(0)

# ---- 落盘特征表 ----
feats=[("div_richness",rich.astype(float),"diversity"),("div_shannon",shan,"diversity")]
for k in range(10): feats.append((f"pcoa_axis{k+1}",ax[:,k],"pcoa"))
for k,g in enumerate(genera_k): feats.append((f"genus_CLR_{g.replace(' ','_')}",gclr[k],"genus_clr"))
with open(f"{OUT}/features_90.tsv","w") as f:
    f.write("sample\t"+"\t".join(n for n,_,_ in feats)+"\n")
    for j,s in enumerate(samples):
        f.write(s+"\t"+"\t".join(f"{v[j]:.6g}" for _,v,_ in feats)+"\n")
with open(f"{OUT}/features_meta.tsv","w") as f:
    f.write("feature\tfamily\n")
    for n,_,fam in feats: f.write(f"{n}\t{fam}\n")

stats={
 "node":socket.gethostname(),"numpy":np.__version__,
 "time_cst":datetime.datetime.now(datetime.timezone(datetime.timedelta(hours=8))).strftime("%F %T CST"),
 "input_sha256":in_sha,
 "bins_total":2054,"bins_pass_filter":int(keep.sum()),
 "filter_rule":"prevalence>=10% AND max proportion>=1e-5（预注册：流行率<10% 或 最大相对丰度<1e-5 剔除）",
 "zero_method":"multiplicative replacement δ_s=0.5×样本内最小非零比例（主口径；伪计数臂留4.2）",
 "pcoa_var_explained_10axes":[round(float(x),4) for x in evr[:10]],
 "pcoa_axis_sign_rule":"每轴以|score|最大样本为正（跨运行比较仍须 Procrustes）",
 "genus_bins_annotated":int(n_annot),"genus_bins_unannotated":2054-int(n_annot),
 "genus_total":len(genera),"genus_pass_filter":int(gkeep.sum()),
 "genus_assigned_fraction_per_sample":{"min":round(float(assigned_frac.min()),4),"median":round(float(np.median(assigned_frac)),4),"max":round(float(assigned_frac.max()),4)},
 "batch_levels":sorted(set(d["batch"] for d in des.values())),
 "batch_x_garden":{g:{b:sum(1 for s in samples if des[s]["garden"]==g and des[s]["batch"]==b) for b in sorted(set(d['batch'] for d in des.values()))} for g in sorted(set(d['garden'] for d in des.values()))},
 "trees_with_mixed_batch":mixed,
 "n_features_total":len(feats),
 "chip_note":"芯片号 7 水平且 N 园=单芯片(与园完全混叠)，不能与园同入固定效应；建库批次(2 水平)在 C/J/K/Z 园内有变异，可估。冻结文本『建库批次』按字面取建库开始日期。",
}
open(f"{OUT}/features_build_stats.json","w").write(json.dumps(stats,ensure_ascii=False,indent=2)+"\n")
print(f"[代码统计|可信] 特征构建：bins 过滤 {keep.sum()}/2054；属注释 bins {n_annot}/2054；属 {len(genera)}→过滤后 {gkeep.sum()}；特征总数 {len(feats)}（diversity 2 + pcoa 10 + genus {gkeep.sum()}）；树内批次混杂树数 {len(mixed)}")
