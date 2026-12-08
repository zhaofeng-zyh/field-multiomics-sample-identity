#!/usr/bin/env python3
# §二.5 配对断言第一：本脚本第一个判据 = 代谢×根际×基因型三方树级配对断言（失败即停机）
# 冻结依据：CV防泄漏方案_冻结_20260828.md v3（单位=树；预测线主分析 28 树；含 BL12 29 树仅敏感性）
import csv, gzip, hashlib, json, math, socket, datetime, os, sys
import numpy as np

P = os.path.join(os.environ.get("DATA_DIR", "."), "project")
OUT = f"{P}/_analysis/24_P4_4.1_4.2_20260902/out/prep"
IN = {
 "met_qc2544":  os.path.join(os.environ.get("DATA_DIR", "."), "analysis/05_metabolome_transcriptome/met_matrix_QCfilt_2544.csv"),
 "met_raw2781": os.path.join(os.environ.get("DATA_DIR", "."), "analysis/05_metabolome_transcriptome/met_matrix_30.tsv"),
 "pairing12":   f"{P}/_run_status/receipts/1.2_代谢组30样_四方配对_20260827.tsv",
 "design90":    f"{P}/_analysis/23_P3_3.1_3.2_20260902/out/design90_with_batch.tsv",
 "tree_garden71": f"{P}/_analysis/15_M1M2_run_20260828/out/tree_garden71.tsv",
 "matrix_RA":   f"{P}/_analysis/22_M2_P3_prep_20260902/matrix_RA_90x2054.tsv",
 "geno71":      f"{P}/_analysis/15_M1M2_run_20260828/out/tree_geno_71.tsv.gz",
}
EXPECT_SHA = {
 "met_qc2544":  "f4079e5e2adcca587ede4d100044b96c387a6d7037c283cab4d10d81c1d80820",
 "met_raw2781": "9e9d4abadee52a8cca0547176c021e6698acb6030f5de35d712c98219eb8ee92",
 "design90":    "cf433b20755f58a474b80a01dc58c807793aa0b99467124cedca447bfb36664f",
 "matrix_RA":   "edbae8ad3239a13c179e56296ddaf690445d623a723fbdecb73cad946dd68054",
 "geno71":      "70506b303a5b7db4d5229ba569cfcd09de241272ea863b5a8acb5b8d768f07d0",
}
def sha(p):
    h=hashlib.sha256()
    with open(p,'rb') as f:
        for ch in iter(lambda:f.read(1<<20),b''): h.update(ch)
    return h.hexdigest()
in_sha = {k: sha(v) for k,v in IN.items()}
for k,v in EXPECT_SHA.items():
    assert in_sha[k]==v, f"输入漂移停机: {k} {in_sha[k]} != {v}"

# ---------- 配对断言（第一判据） ----------
pair = list(csv.DictReader(open(IN["pairing12"]), delimiter="\t"))
assert len(pair)==30
tg = {}
for l in open(IN["tree_garden71"]).readlines()[1:]:
    t,g = l.rstrip("\n").split("\t")[:2]; tg[t]=g
des = list(csv.DictReader(open(IN["design90"]), delimiter="\t"))
tree_rhizo = {}
for r in des: tree_rhizo.setdefault(r["tree"],[]).append(r["sample"])
# 基因型树列
with gzip.open(IN["geno71"],'rt') as f:
    geno_hdr = f.readline().rstrip("\n").split("\t")
geno_trees = set(geno_hdr[4:]); assert len(geno_trees)==71

met2tree = {}     # 代谢样→树
tree_status = {}  # 树→(纳排)
for r in pair:
    s = r["代谢样(=叶样ID)"]; t = r["田间树"]
    met2tree[s]=t
    incl = (r["状态"]=="OK")
    tree_status.setdefault(t, []).append((s, incl))
# 断言 A：30 代谢样均落在 71 树表中、同树有根际样、树在基因型矩阵中
pa = {"assert":"三方树级配对（代谢×根际×基因型）","fails":[]}
for s,t in met2tree.items():
    ok = (t in tg) and (t in tree_rhizo) and (t in geno_trees)
    if not ok: pa["fails"].append({"met_sample":s,"tree":t,"in_tg71":t in tg,"has_rhizo":t in tree_rhizo,"in_geno":t in geno_trees})
assert not pa["fails"], pa
# 断言 B：主分析集 = 状态 OK 的 29 样 → 28 树；BL12 排除
main_samples = sorted([r["代谢样(=叶样ID)"] for r in pair if r["状态"]=="OK"])
assert len(main_samples)==29 and "BL12" not in main_samples
main_trees = sorted(set(met2tree[s] for s in main_samples)); assert len(main_trees)==28
sens_samples = sorted(met2tree.keys()); sens_trees = sorted(set(met2tree.values()))
assert len(sens_samples)==30 and len(sens_trees)==29
# 断言 C：B/K 同树多根际样在树级单位下天然不跨折（结构性，记录树重复数）
pa.update({"n_main_samples":29,"n_main_trees":28,"n_sens_samples":30,"n_sens_trees":29,
 "kl10_kl15_same_tree": met2tree["KL10"]==met2tree["KL15"],
 "trees_with_3_rhizo": sorted([t for t in main_trees if len(tree_rhizo[t])==3])})
assert pa["kl10_kl15_same_tree"]

os.makedirs(OUT, exist_ok=True)

# ---------- 代谢矩阵 → 树级（强度级 NA 感知均值；KL10/KL15 → K-田间树5） ----------
def read_met_qc():
    rows=list(csv.reader(open(IN["met_qc2544"])))
    hdr=rows[0]; sidx={h:i for i,h in enumerate(hdr) if h in main_samples}
    assert len(sidx)==29
    ids=[r[0] for r in rows[1:]]
    M=np.full((len(ids),29),np.nan)
    ss=sorted(sidx.keys())
    for i,r in enumerate(rows[1:]):
        for j,s in enumerate(ss):
            x=r[sidx[s]]
            if x not in ("NA",""): M[i,j]=float(x)
    return ids, ss, M
def read_met_raw():
    rows=[l.rstrip("\n").split("\t") for l in open(IN["met_raw2781"])]
    hdr=rows[0]; sidx={h.strip():i for i,h in enumerate(hdr) if h.strip() in sens_samples}
    assert len(sidx)==30
    ids=[r[0] for r in rows[1:]]
    M=np.full((len(ids),30),np.nan)
    ss=sorted(sidx.keys())
    for i,r in enumerate(rows[1:]):
        for j,s in enumerate(ss):
            x=r[sidx[s]].strip()
            if x not in ("NA",""): M[i,j]=float(x)
    return ids, ss, M

def tree_level(ids, ss, M, trees):
    T=np.full((len(ids),len(trees)),np.nan)
    for k,t in enumerate(trees):
        cols=[j for j,s in enumerate(ss) if met2tree[s]==t]
        sub=M[:,cols]
        with np.errstate(all='ignore'):
            T[:,k]=np.nanmean(sub,axis=1)
    return T

ids_qc, ss_qc, Mqc = read_met_qc()
ids_raw, ss_raw, Mraw = read_met_raw()
T28 = tree_level(ids_qc, ss_qc, Mqc, main_trees)     # 2544 × 28（强度，NA 保留，折内插补）
T29 = tree_level(ids_raw, ss_raw, Mraw, sens_trees)  # 2781 × 29

def write_mat(path, ids, trees, T):
    with open(path,"w") as f:
        f.write("met_id\t"+"\t".join(trees)+"\n")
        for i,mid in enumerate(ids):
            f.write(mid+"\t"+"\t".join("NA" if math.isnan(v) else f"{v:.6g}" for v in T[i])+"\n")
write_mat(f"{OUT}/met_tree28_intensity.tsv", ids_qc, main_trees, T28)
write_mat(f"{OUT}/met_tree29_intensity.tsv", ids_raw, sens_trees, T29)

# ---------- 树级元数据（园、批次多数决、根际数） ----------
tree_batch = {}
for r in des: tree_batch.setdefault(r["tree"],[]).append(r["batch"])
with open(f"{OUT}/tree_meta_pred.tsv","w") as f:
    f.write("tree\tgarden\tbatch_majority\tbatch_detail\tn_rhizo\tn_met_main\tn_met_sens\n")
    for t in sens_trees:
        bs = tree_batch[t]; maj = max(sorted(set(bs)), key=lambda b: bs.count(b))
        nm = sum(1 for s in main_samples if met2tree[s]==t)
        nsn= sum(1 for s in sens_samples if met2tree[s]==t)
        f.write(f"{t}\t{tg[t]}\t{maj}\t{'|'.join(sorted(set(bs)))}\t{len(bs)}\t{nm}\t{nsn}\n")

# ---------- 根际组成 → 树级（比例均值，再闭合） ----------
with open(IN["matrix_RA"]) as f:
    hdr=f.readline().rstrip("\n").split("\t"); rsamp=hdr[1:]
    bins=[]; M=[]
    for l in f:
        r=l.rstrip("\n").split("\t"); bins.append(r[0]); M.append([float(x) for x in r[1:]])
M=np.array(M); assert M.shape==(2054,90)
Pm=M/100.0; comp=Pm/Pm.sum(0)
si={s:j for j,s in enumerate(rsamp)}
C29=np.zeros((2054,len(sens_trees)))
for k,t in enumerate(sens_trees):
    cols=[si[s] for s in tree_rhizo[t]]
    v=comp[:,cols].mean(1); C29[:,k]=v/v.sum()
with open(f"{OUT}/comp_tree29.tsv","w") as f:
    f.write("bin\t"+"\t".join(sens_trees)+"\n")
    for i,b in enumerate(bins):
        f.write(b+"\t"+"\t".join(f"{v:.8g}" for v in C29[i])+"\n")

# ---------- 基因型剂量矩阵（71 树，NA 保留） ----------
conv={"0/0":"0","0/1":"1","1/0":"1","1/1":"2","./.":"NA"}
with gzip.open(IN["geno71"],'rt') as f, open(f"{OUT}/geno_dosage71.tsv","w") as g:
    hdr=f.readline().rstrip("\n").split("\t")
    g.write("chrom\tpos\t"+"\t".join(hdr[4:])+"\n")
    n=0
    for l in f:
        r=l.rstrip("\n").split("\t")
        g.write(r[0]+"\t"+r[1]+"\t"+"\t".join(conv[x] for x in r[4:])+"\n"); n+=1
assert n==5985

out_sha={os.path.basename(p): sha(p) for p in [
 f"{OUT}/met_tree28_intensity.tsv", f"{OUT}/met_tree29_intensity.tsv",
 f"{OUT}/tree_meta_pred.tsv", f"{OUT}/comp_tree29.tsv", f"{OUT}/geno_dosage71.tsv"]}
meta={"node":socket.gethostname(),"numpy":np.__version__,
 "time_cst":datetime.datetime.now(datetime.timezone(datetime.timedelta(hours=8))).strftime("%F %T CST"),
 "input_sha256":in_sha,"output_sha256":out_sha,"pairing_assert":pa,
 "met_na_cells_qc_tree28":int(np.isnan(T28).sum()),"met_na_cells_raw_tree29":int(np.isnan(T29).sum()),
 "aggregation":"代谢=同树样本强度 NA 感知均值(仅 K-田间树5 两样)；根际=同树样本比例均值再闭合；批次=树内多数决(K 园 2:1)",
 "note_tree_missing_filter":"树级基因型缺失率最大 0.1183 < 0.30，冻结树过滤条款空转（如实记）"}
json.dump(meta, open(f"{OUT}/prep_stats.json","w"), ensure_ascii=False, indent=1)
print(f"[代码统计|可信] prep 完成：配对断言 PASS(29样/28树主·30样/29树敏)；met NA 树级 QC28={int(np.isnan(T28).sum())} raw29={int(np.isnan(T29).sum())}；comp 2054×29；geno 5985×71")
