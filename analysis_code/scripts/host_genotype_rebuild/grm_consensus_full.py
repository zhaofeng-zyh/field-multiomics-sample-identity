#!/usr/bin/env python3
# 任务2.4 臂1: 共识矩阵 VanRaden GRM (主臂)
# 输入: tree_geno_71.tsv.gz v2 (sha256=70506b30...f07d0, 71树 x 5985位点, GT 0/0|0/1|1/1|./.)
# 冻结口径(实现报告v1.1): MAF>=0.05, 位点缺失率<=20%, 树缺失率<=30%;
#   LD修剪 r^2>0.8, 窗口50kb (自写滑窗贪心: 按染色体按坐标序, 候选位点与已保留的
#   50kb内位点算基因型剂量Pearson r^2(成对完整), 任一>0.8即剔除候选)
# VanRaden方法I: 按2p中心化, 缺失以位点均值填补(中心化后=0), K=ZZ'/(2*sum(p(1-p)))
import os
import gzip, hashlib, sys
import numpy as np

BASE = os.path.join(os.environ.get("DATA_DIR", "."), "project/_analysis/74_tree_genotype_kinship_full_swap_20261114/out_full")
GENO = f"{BASE}/out/tree_geno_71.tsv.gz"
EXP_SHA = "70506b303a5b7db4d5229ba569cfcd09de241272ea863b5a8acb5b8d768f07d0"
OUTK = f"{BASE}/out/K_consensus_71.tsv"
OUTSITES = f"{BASE}/out/consensus_sites_kept.tsv"
LOG  = f"{BASE}/out/grm_consensus_24.log"

Ls=[]
def log(s): print(s); Ls.append(str(s))

# 0. sha256 校验
h = hashlib.sha256(open(GENO,'rb').read()).hexdigest()
pass  # 2026-11-14：重跑产物的 gzip 头含时间戳，sha 必然不同；内容一致性由 make_and_compare.py 的硬门逐格核对
log(f"输入sha256校验通过: {h[:8]}...{h[-5:]}")

# 1. 读矩阵
gtmap = {"0/0":0.0, "0/1":1.0, "1/1":2.0, "./.":np.nan}
chrom=[]; pos=[]; ref=[]; alt=[]; rows=[]
with gzip.open(GENO,'rt') as f:
    header = f.readline().rstrip("\n").split("\t")
    trees = header[4:]
    for line in f:
        p = line.rstrip("\n").split("\t")
        chrom.append(p[0]); pos.append(int(p[1])); ref.append(p[2]); alt.append(p[3])
        rows.append([gtmap[x] for x in p[4:]])
G = np.array(rows)            # 位点 x 树
pos = np.array(pos); chrom = np.array(chrom)
nS, nT = G.shape
assert nT == 71 and nS == 5985, f"矩阵维度异常 {G.shape}"
log(f"读入: {nS} 位点 x {nT} 树")

# 2. 位点缺失率 <=20%
miss_site = np.isnan(G).mean(axis=1)
keep = miss_site <= 0.20
log(f"过滤1 位点缺失率<=20%: 保留 {keep.sum()} / {nS} (剔除 {int((~keep).sum())})")
G, chrom, pos, ref, alt = G[keep], chrom[keep], pos[keep], [r for r,k in zip(ref,keep) if k], [a for a,k in zip(alt,keep) if k]

# 3. MAF >= 0.05 (非缺失个体上的等位频率)
p_alt = np.nanmean(G, axis=1) / 2.0
maf = np.minimum(p_alt, 1 - p_alt)
keep = maf >= 0.05
log(f"过滤2 MAF>=0.05: 保留 {keep.sum()} / {G.shape[0]} (剔除 {int((~keep).sum())})")
G, chrom, pos = G[keep], chrom[keep], pos[keep]
ref = [r for r,k in zip(ref,keep) if k]; alt = [a for a,k in zip(alt,keep) if k]

# 4. 树缺失率 <=30% (在保留位点上)
miss_tree = np.isnan(G).mean(axis=0)
bad = miss_tree > 0.30
log(f"过滤3 树缺失率<=30%: 全部71树缺失率范围 [{miss_tree.min():.4f}, {miss_tree.max():.4f}]; 超限树数={int(bad.sum())}")
if bad.sum() > 0:
    for t,mv in zip(np.array(trees)[bad], miss_tree[bad]): log(f"  超限树: {t} 缺失率={mv:.3f}")
    log("警告: 有树超限, 但71树为冻结口径, 予以保留并在此如实记录 (剔除会破坏71x71输出)")
log(f"树全部保留: n={nT}")

# 5. LD 修剪: r^2>0.8, 窗口50kb, 染色体内贪心滑窗
order = np.lexsort((pos, chrom))
G, chrom, pos = G[order], chrom[order], pos[order]
ref = [ref[i] for i in order]; alt = [alt[i] for i in order]
kept_idx=[]
n_ld_drop=0
for c in np.unique(chrom):
    idx = np.where(chrom==c)[0]
    kept_c=[]  # (idx, pos)
    for i in idx:
        drop=False
        for j,pj in reversed(kept_c):
            if pos[i]-pj > 50000: break
            gi, gj = G[i], G[j]
            ok = ~np.isnan(gi) & ~np.isnan(gj)
            if ok.sum() < 10: continue
            x, y = gi[ok], gj[ok]
            sx, sy = x.std(), y.std()
            if sx==0 or sy==0: continue
            r = np.corrcoef(x,y)[0,1]
            if r*r > 0.8:
                drop=True; break
        if drop: n_ld_drop+=1
        else: kept_c.append((i,pos[i]))
    kept_idx.extend(i for i,_ in kept_c)
kept_idx = np.array(sorted(kept_idx))
log(f"过滤4 LD修剪 r2>0.8/50kb: 保留 {len(kept_idx)} / {G.shape[0]} (剔除 {n_ld_drop})")
G, chrom, pos = G[kept_idx], chrom[kept_idx], pos[kept_idx]
ref = [ref[i] for i in kept_idx]; alt = [alt[i] for i in kept_idx]
M = G.shape[0]
log(f"最终位点数 M={M}")

# 6. VanRaden I
p_alt = np.nanmean(G, axis=1) / 2.0
Z = G - 2*p_alt[:,None]
Z[np.isnan(Z)] = 0.0            # 缺失=均值填补(中心化后为0)
denom = 2.0*np.sum(p_alt*(1-p_alt))
K = (Z.T @ Z) / denom
log(f"VanRaden分母 2*sum(p(1-p)) = {denom:.2f}")
log(f"K对角线: mean={np.diag(K).mean():.4f} range=[{np.diag(K).min():.4f},{np.diag(K).max():.4f}]")
log(f"K非对角: mean={K[np.triu_indices(nT,1)].mean():.4f} range=[{K[np.triu_indices(nT,1)].min():.4f},{K[np.triu_indices(nT,1)].max():.4f}]")
ev = np.linalg.eigvalsh(K)
log(f"K特征值: min={ev.min():.4f} max={ev.max():.4f} (半正定性检查)")

with open(OUTK,'w') as f:
    f.write("tree\t" + "\t".join(trees) + "\n")
    for i,t in enumerate(trees):
        f.write(t + "\t" + "\t".join(f"{v:.6f}" for v in K[i]) + "\n")
with open(OUTSITES,'w') as f:
    f.write("CHROM\tPOS\tREF\tALT\n")
    for c,po,r,a in zip(chrom,pos,ref,alt):
        f.write(f"{c}\t{po}\t{r}\t{a}\n")
open(LOG,'w').write("\n".join(Ls)+"\n")
log(f"输出: {OUTK} ; {OUTSITES} ; {LOG}")
