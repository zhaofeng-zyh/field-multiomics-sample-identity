#!/usr/bin/env python3
# 组合矩阵（冻结：方法学 v1.1 §C.2/C.3/C.4 + 分阶段计划 4.2）：
#   {含N,去N} × {CLR-Aitchison, Bray-Curtis} × {multiplicative replacement, 伪计数}
#   BC 对零值法不敏感（BC 在含零相对丰度上直接计算，无需零值替换）——BC 两个零值格合并为一格，如实声明
#   BC 格特征 = BC-PCoA 前 10 轴 + diversity；genus_clr 族只随零值法变（距离选择不作用于它）
import json, hashlib, socket, datetime, csv, argparse, os
import numpy as np
assert np.__version__=="2.5.1"

ap = argparse.ArgumentParser()
ap.add_argument("--zero", choices=["mr","pc"], required=True)
ap.add_argument("--dist", choices=["aitchison","bc"], required=True)
ap.add_argument("--dropn", type=int, choices=[0,1], required=True)
ap.add_argument("--tag", required=True)
A = ap.parse_args()

P=os.path.join(os.environ.get("DATA_DIR", "."), "project")
OUT=f"{P}/_analysis/24_P4_4.1_4.2_20260902/out/p42"
MRA=f"{P}/_analysis/22_M2_P3_prep_20260902/matrix_RA_90x2054.tsv"
DES=f"{P}/_analysis/23_P3_3.1_3.2_20260902/out/design90_with_batch.tsv"
TAXB=os.path.join(os.environ.get("DATA_DIR", "."), "raw_data/vendor_metagenome/MAG/MAGS.bac120.summary.txt")
TAXA=os.path.join(os.environ.get("DATA_DIR", "."), "raw_data/vendor_metagenome/MAG/MAGS.ar53.summary.txt")
def sha(p):
    h=hashlib.sha256()
    with open(p,'rb') as f:
        for ch in iter(lambda:f.read(1<<20),b''): h.update(ch)
    return h.hexdigest()
in_sha={k:sha(v) for k,v in [("matrix_RA",MRA),("design",DES),("tax_bac120",TAXB),("tax_ar53",TAXA)]}
assert in_sha["matrix_RA"].startswith("edbae8ad3239")
assert in_sha["design"].startswith("cf433b20755f")

des=list(csv.DictReader(open(DES),delimiter="\t"))
with open(MRA) as f:
    hdr=f.readline().rstrip("\n").split("\t"); samples_all=hdr[1:]
    bins=[]; M=[]
    for l in f:
        r=l.rstrip("\n").split("\t"); bins.append(r[0]); M.append([float(x) for x in r[1:]])
M=np.array(M); assert M.shape==(2054,90)
dmap={r["sample"]:r for r in des}
if A.dropn:
    samples=[s for s in samples_all if dmap[s]["garden"]!="牛洛河"]
else:
    samples=list(samples_all)
sidx=[samples_all.index(s) for s in samples]
M=M[:,sidx]; n=len(samples)
assert n==(75 if A.dropn else 90)
Pmat=M/100.0; comp=Pmat/Pmat.sum(0)

def zero_replace(X, method):     # 列=样本
    Y=X.copy()
    for j in range(X.shape[1]):
        x=Y[:,j]; z=x==0; d=0.5*x[x>0].min()
        if method=="mr":
            if z.any():
                x[z]=d; x[~z]*= (1-z.sum()*d)/x[~z].sum()
        else:
            x=x+d; x=x/x.sum()
        Y[:,j]=x
    return Y

rich=(M>0).sum(0).astype(float)
shan=np.array([-(c[c>0]*np.log(c[c>0])).sum() for c in comp.T])
feats=[("div_richness",rich,"diversity"),("div_shannon",shan,"diversity")]

def sign_fix(ax):
    for k in range(ax.shape[1]):
        i=np.abs(ax[:,k]).argmax()
        if ax[i,k]<0: ax[:,k]*=-1
    return ax

prev=(M>0).sum(1)/n; mx=comp.max(1)
keep=(prev>=0.10)&(mx>=1e-5)
if A.dist=="aitchison":
    sub=comp[keep]; sub=sub/sub.sum(0)
    subr=zero_replace(sub, A.zero)
    clr=np.log(subr)-np.log(subr).mean(0)
    Z=(clr-clr.mean(1,keepdims=True)).T
    U,S,Vt=np.linalg.svd(Z,full_matrices=False)
    scores=U*S; evr=(S**2)/(S**2).sum()
    ax=sign_fix(scores[:,:10].copy()); fam="pcoa"
else:
    sub=comp[keep]; sub=sub/sub.sum(0)          # 闭合子组成，保零，直接 BC
    Dm=np.zeros((n,n))
    for i in range(n):
        Dm[i]=0.5*np.abs(sub[:,[i]]-sub).sum(0)
    J=np.eye(n)-np.ones((n,n))/n
    B=-0.5*J@(Dm**2)@J
    w,V=np.linalg.eigh(B); o=np.argsort(w)[::-1]; w=w[o]; V=V[:,o]
    pos=w>1e-10
    scores=V[:,pos]*np.sqrt(w[pos]); evr=w[pos]/w[pos].sum()
    ax=sign_fix(scores[:,:10].copy()); fam="pcoa"
for k in range(10): feats.append((f"pcoa_axis{k+1}",ax[:,k],fam))

genus_stats={}
if A.dist=="aitchison":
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
    genera=sorted(set(gen_of.values()))
    G=np.zeros((len(genera),n)); gi={g:k for k,g in enumerate(genera)}
    for i,g in gen_of.items(): G[gi[g]]+=comp[i]
    gprev=(G>0).sum(1)/n; gmx=G.max(1)
    gkeep=(gprev>=0.10)&(gmx>=1e-5)
    Gs=G[gkeep]; genera_k=[g for g,k0 in zip(genera,gkeep) if k0]
    Gs=Gs/Gs.sum(0)
    Gr=zero_replace(Gs, A.zero)
    gclr=np.log(Gr)-np.log(Gr).mean(0)
    for k,g in enumerate(genera_k): feats.append((f"genus_CLR_{g.replace(' ','_')}",gclr[k],"genus_clr"))
    genus_stats={"genus_total":len(genera),"genus_pass_filter":int(gkeep.sum())}

os.makedirs(OUT,exist_ok=True)
with open(f"{OUT}/features_{A.tag}.tsv","w") as f:
    f.write("sample\t"+"\t".join(nm for nm,_,_ in feats)+"\n")
    for j,s in enumerate(samples):
        f.write(s+"\t"+"\t".join(f"{v[j]:.6g}" for _,v,_ in feats)+"\n")
with open(f"{OUT}/features_meta_{A.tag}.tsv","w") as f:
    f.write("feature\tfamily\n")
    for nm,_,fm in feats: f.write(f"{nm}\t{fm}\n")
with open(f"{OUT}/design_{A.tag}.tsv","w") as f:
    f.write("sample\ttree\tgarden\tbatch\tchip\n")
    for s in samples:
        d=dmap[s]; f.write(f"{s}\t{d['tree']}\t{d['garden']}\t{d['batch']}\t{d['chip']}\n")
stats={"tag":A.tag,"zero":A.zero,"dist":A.dist,"dropn":A.dropn,
 "node":socket.gethostname(),"numpy":np.__version__,
 "time_cst":datetime.datetime.now(datetime.timezone(datetime.timedelta(hours=8))).strftime("%F %T CST"),
 "input_sha256":in_sha,"n_samples":n,"bins_pass_filter":int(keep.sum()),
 "pcoa_var_explained_10axes":[round(float(x),4) for x in evr[:10]],
 "n_features":len(feats), **genus_stats}
json.dump(stats,open(f"{OUT}/features_build_stats_{A.tag}.json","w"),ensure_ascii=False,indent=1)
print(f"[代码统计|可信] {A.tag}: n={n} bins过滤 {keep.sum()}/2054 特征 {len(feats)} (zero={A.zero} dist={A.dist} dropN={A.dropn})")
