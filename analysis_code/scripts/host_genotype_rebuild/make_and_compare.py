#!/usr/bin/env python3
# 2026-11-14 比较：原树号(KL7 在 K-田间树2) 与 完整互换版(KL7 在 K-田间树4) 的树级共识基因型和亲缘矩阵
import os
import gzip, sys, hashlib
import numpy as np
D=os.path.join(os.environ.get("DATA_DIR", "."), "project/_analysis/74_tree_genotype_kinship_full_swap_20261114")
S15=os.path.join(os.environ.get("DATA_DIR", "."), "project/_analysis/15_M1M2_run_20260828")
def rd(p):
    with gzip.open(p,"rt") as f:
        h=f.readline().rstrip("\n").split("\t"); rows=[l.rstrip("\n").split("\t") for l in f]
    return h,rows
h0,r0=rd(S15+"/out/tree_geno_71.tsv.gz"); h1,r1=rd(D+"/out_orig/out/tree_geno_71.tsv.gz"); h2,r2=rd(D+"/out_full/out/tree_geno_71.tsv.gz")
assert h0==h1 and r0==r1, "硬门失败：用原树号重跑未复现既有 tree_geno_71"
print("硬门通过：原树号重跑的树级基因型与既有产物逐格相同（%d 位点 × %d 树）"%(len(r0),len(h0)-4))
assert h0==h2 and len(r0)==len(r2)
for j,t in enumerate(h0[4:],start=4):
    a=[x[j] for x in r0]; b=[x[j] for x in r2]; d=sum(1 for x,y in zip(a,b) if x!=y)
    if d:
        m2c=sum(1 for x,y in zip(a,b) if x=="./." and y!="./."); c2m=sum(1 for x,y in zip(a,b) if x!="./." and y=="./."); chg=d-m2c-c2m
        print("树 %s: 变化 %d 格（缺失→有值 %d，有值→缺失 %d，基因型改变 %d）；有值位点 %d → %d"%(t,d,m2c,c2m,chg,sum(1 for x in a if x!="./."),sum(1 for x in b if x!="./.")))
def rk(p):
    L=[l.rstrip("\n").split("\t") for l in open(p)]; ids=L[0][1:]; return ids,np.array([[float(x) for x in l[1:]] for l in L[1:]])
i0,K0=rk(S15+"/out/K_consensus_71.tsv"); i1,K1=rk(D+"/out_orig/out/K_consensus_71.tsv"); i2,K2=rk(D+"/out_full/out/K_consensus_71.tsv")
assert i0==i1 and np.allclose(K0,K1,atol=1e-9), "硬门失败：原树号重跑未复现既有 K_consensus_71"
print("硬门通过：原树号重跑的亲缘矩阵与既有产物一致")
assert i0==i2
dK=K2-K0; iu=np.triu_indices(len(i0),1)
print("位点数：原 %d ，完整互换版 %d"%(sum(1 for _ in open(S15+"/out/consensus_sites_kept.tsv"))-1, sum(1 for _ in open(D+"/out_full/out/consensus_sites_kept.tsv"))-1))
print("亲缘矩阵差异：最大绝对差 %.5f ；非对角元相关 %.6f ；对角元最大绝对差 %.5f"%(np.abs(dK).max(), np.corrcoef(K0[iu],K2[iu])[0,1], np.abs(np.diag(dK)).max()))
w=np.unravel_index(np.abs(dK).argmax(),dK.shape); print("最大差所在：%s × %s ，原 %.4f → 新 %.4f"%(i0[w[0]],i0[w[1]],K0[w],K2[w]))
for t in ("K-田间树2","K-田间树4"):
    k=i0.index(t); print("%s 所在行的最大绝对差 %.5f"%(t,np.abs(dK[k]).max()))
oth=[k for k,t in enumerate(i0) if t not in ("K-田间树2","K-田间树4")]
print("不含这两棵树的子矩阵最大绝对差 %.6f"%np.abs(dK[np.ix_(oth,oth)]).max())
e0=np.linalg.eigvalsh(K0)[::-1]; e2=np.linalg.eigvalsh(K2)[::-1]
print("前 5 个特征值：原 %s ；新 %s"%(" ".join("%.4f"%x for x in e0[:5])," ".join("%.4f"%x for x in e2[:5])))
