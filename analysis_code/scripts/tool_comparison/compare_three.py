#!/usr/bin/env python3
# 2026-11-14 三工具同数据对比：rnafp(bcftools gtcheck 一致度) / somalier 0.3.7 / NGSCheckMate 1.0.1
# 同一批 165 个 RNA 文库、同一组 5,985 个位点。只读输入，输出到 run/compare/。数字全部由本脚本计算。
import csv, os, sys, itertools, collections
D=os.path.join(os.environ.get("DATA_DIR", "."), "project/_analysis/71_fingerprint_tool_comparison_20261114"); R=D+"/run"; O=R+"/compare"; os.makedirs(O,exist_ok=True)
FT=os.path.join(os.environ.get("DATA_DIR", "."), "metadata/冻结映射表_canonical_v5_20260718.csv")
GT=os.path.join(os.environ.get("DATA_DIR", "."), "analysis/fp/out_v2/gtcheck.txt")
out=open(O+"/summary.txt","w",encoding="utf-8")
def P(*a):
    s=" ".join(str(x) for x in a); print(s); out.write(s+"\n")
# ---- 标签 ----
meta={}
for x in csv.DictReader(open(FT,encoding="utf-8-sig")):
    meta[x["原始样本ID"]]=dict(garden=x["园"],tissue=x["组织"],tree=x["第一手田间树_20260716"].strip())
# 15 个景迈根文库的 BAM 以厂商交付名(R2306…)命名，按桥接表换回采样编号（与 a1_multiverse_v2.R 第 29–31 行同一张表）
BR=os.path.join(os.environ.get("DATA_DIR", "."), "sample_ids/03_vendor_delivery_manifests/R2306桥接表_由MyPassport文件夹名解出_20260716.csv")
r2m={x["华大交付名"]:x["原始采样编号"] for x in csv.DictReader(open(BR,encoding="utf-8-sig"))}
def nmz(s): return r2m.get(s,s)
# ---- rnafp ----
rn={}; ns={}
for line in open(GT):
    if not line.startswith("DCv2"): continue
    p=line.rstrip("\n").split("\t"); a,b=nmz(p[1]),nmz(p[2]); comp=int(p[5]); m=int(p[6])
    k=tuple(sorted((a,b))); rn[k]=(m/comp if comp else float("nan")); ns[k]=comp
samples=sorted(set(s for k in rn for s in k))
assert len(samples)==165, len(samples)
assert all(s in meta for s in samples), [s for s in samples if s not in meta]
# ---- somalier ----
so_rel={}; so_con={}; so_n={}
for x in csv.DictReader(open(R+"/som/rel.pairs.tsv"),delimiter="\t"):
    k=tuple(sorted((nmz(x["#sample_a"]),nmz(x["sample_b"])))); so_rel[k]=float(x["relatedness"]); so_con[k]=float(x["concordance"]); so_n[k]=int(x["n"])
# ---- NGSCheckMate ----
nc={}; ncm={}
for line in open(R+"/ncm/ncm_all.txt"):
    p=line.rstrip("\n").split("\t")
    if len(p)<4: continue
    k=tuple(sorted((nmz(p[0].replace(".vcf","")),nmz(p[2].replace(".vcf",""))))); nc[k]=float(p[3]); ncm[k]=(p[1]=="matched")
LOW=[nmz(l.split()[0]) for l in open(R+"/low_site_libs.txt") if l.strip()]
P("剔除的低位点文库(单文库基因分型位点<=1000):"," ".join(LOW) or "无")
samples=[s for s in samples if s not in LOW]
pairs=[tuple(sorted(k)) for k in itertools.combinations(samples,2)]
P("参与对比的文库 %d 个，文库对 %d 对"%(len(samples),len(pairs)))
assert len(pairs)==len(samples)*(len(samples)-1)//2 and len(samples)>=162
for name,d in (("rnafp",rn),("somalier",so_rel),("NGSCheckMate",nc)):
    miss=[k for k in pairs if k not in d]; assert not miss, (name,len(miss),miss[:3])
# ---- 两套标签 ----
def lab(s,ver):
    g=meta[s]["garden"]; t=meta[s]["tree"]
    if ver=="cor":
        if s=="BL12": return None
        t={"BL3":"B-田间树2","KL9":"K-田间树2","KL7":"K-田间树4"}.get(s,t)
    return (g,t) if t else None
assert meta["KL7"]["tree"]=="K-田间树2" and meta["KL9"]["tree"]=="K-田间树4" and meta["BL3"]["tree"]=="B-田间树1"
def truth(k,ver):
    a,b=lab(k[0],ver),lab(k[1],ver)
    if a is None or b is None: return None
    return a==b
def auc(pos,neg):
    if not pos or not neg: return float("nan")
    allv=sorted([(v,1) for v in pos]+[(v,0) for v in neg]); r=0.0; i=0; n=len(allv)
    while i<n:
        j=i
        while j<n and allv[j][0]==allv[i][0]: j+=1
        avg=(i+1+j)/2.0
        r+=avg*sum(1 for q in range(i,j) if allv[q][1]==1); i=j
    return (r-len(pos)*(len(pos)+1)/2.0)/(len(pos)*len(neg))
SCORES=[("rnafp_一致度",rn),("somalier_relatedness",so_rel),("somalier_concordance",so_con),("NGSCheckMate_相关系数",nc)]
def scope_ok(k,sc):
    a,b=k; same_g=meta[a]["garden"]==meta[b]["garden"]
    if sc=="全部对": return True
    if sc=="同园对": return same_g
    if sc=="同园叶-叶对": return same_g and meta[a]["tissue"]=="叶" and meta[b]["tissue"]=="叶"
    if sc=="困鹿山与邦崴同园叶-叶对": return same_g and meta[a]["garden"] in ("困鹿山","邦崴") and meta[a]["tissue"]=="叶" and meta[b]["tissue"]=="叶"
# ---- 写逐对表 ----
with open(O+"/pairs_all.csv","w",newline="",encoding="utf-8") as fh:
    w=csv.writer(fh); w.writerow(["a","b","园a","园b","组织a","组织b","登记同树","更正同树","rnafp一致度","rnafp比较位点","somalier_relatedness","somalier_concordance","somalier_n","ncm相关系数","ncm判matched"])
    for k in pairs:
        a,b=k; w.writerow([a,b,meta[a]["garden"],meta[b]["garden"],meta[a]["tissue"],meta[b]["tissue"],truth(k,"reg"),truth(k,"cor"),
                           "%.4f"%rn[k],ns[k],so_rel[k],so_con[k],so_n[k],nc[k],int(ncm[k])])
# ---- 1 分离度 ----
P("== 1. 同树对与异树对的分离度(AUC；同树最小值/异树最大值；越界对数=分数不高于异树最大值的同树对 + 分数不低于同树最小值的异树对) ==")
rows=[]
for ver,vn in (("reg","登记标签"),("cor","更正标签(完整互换,BL12 不计)")):
    for sc in ("全部对","同园对","同园叶-叶对","困鹿山与邦崴同园叶-叶对"):
        ks=[k for k in pairs if scope_ok(k,sc) and truth(k,ver) is not None]
        for nm,d in SCORES:
            pos=[d[k] for k in ks if truth(k,ver)]; neg=[d[k] for k in ks if not truth(k,ver)]
            mn=min(pos); mx=max(neg); ov=sum(1 for v in pos if v<=mx)+sum(1 for v in neg if v>=mn)
            rows.append([vn,sc,nm,len(pos),len(neg),"%.5f"%auc(pos,neg),"%.4f"%mn,"%.4f"%mx,ov])
            P("  %-26s %-10s %-24s 同树 %4d 异树 %5d AUC %.5f 同树最小 %.4f 异树最大 %.4f 越界 %d"%(vn,sc,nm,len(pos),len(neg),auc(pos,neg),mn,mx,ov))
csv.writer(open(O+"/separation.csv","w",newline="",encoding="utf-8")).writerows([["标签","范围","分数","同树对","异树对","AUC","同树最小","异树最大","越界对数"]]+rows)
# ---- 2 各工具自带/惯用判定 ----
P("\n== 2. 按各工具判定规则的同树判定(对更正标签；范围：同园对) ==")
CALL=[("rnafp(一致度≥0.88 且位点≥500)",lambda k: rn[k]>=0.88 and ns[k]>=500),
      ("NGSCheckMate(自带模型 matched)",lambda k: ncm[k]),
      ("somalier(relatedness≥0.8,惯用阈值,非工具内置)",lambda k: so_rel[k]>=0.8)]
ks=[k for k in pairs if scope_ok(k,"同园对") and truth(k,"cor") is not None]
crow=[]
for nm,f in CALL:
    tp=sum(1 for k in ks if truth(k,"cor") and f(k)); fn=sum(1 for k in ks if truth(k,"cor") and not f(k))
    fp=sum(1 for k in ks if not truth(k,"cor") and f(k)); tn=sum(1 for k in ks if not truth(k,"cor") and not f(k))
    crow.append([nm,tp,fn,fp,tn]); P("  %-46s 同树判同 %d / 同树判异 %d / 异树判同 %d / 异树判异 %d"%(nm,tp,fn,fp,tn))
csv.writer(open(O+"/calls_vs_corrected.csv","w",newline="",encoding="utf-8")).writerows([["规则","同树判同","同树判异","异树判同","异树判异"]]+crow)
allk=pairs
ag=collections.Counter((CALL[0][1](k),CALL[1][1](k)) for k in allk)
P("  rnafp 与 NGSCheckMate 判定交叉(全部参与对比的文库对)：都判同 %d / 仅 rnafp %d / 仅 NGSCheckMate %d / 都判异 %d"%(ag[(True,True)],ag[(True,False)],ag[(False,True)],ag[(False,False)]))
# ---- 3 逐文库：最近邻是否在登记树内 ----
P("\n== 3. 逐文库最近邻(同园内分数最高的另一文库)不在登记树内的文库；仅统计登记树内至少还有一个文库的 ==")
flag={}
for nm,d in SCORES:
    bad=[]
    for s in samples:
        mates=[t for t in samples if t!=s and lab(t,"reg")==lab(s,"reg")]
        if not mates: continue
        cand=[t for t in samples if t!=s and meta[t]["garden"]==meta[s]["garden"]]
        best=max(cand,key=lambda t:d[tuple(sorted((s,t)))])
        if lab(best,"reg")!=lab(s,"reg"): bad.append(s)
    flag[nm]=set(bad); P("  %-24s %d 个: %s"%(nm,len(bad)," ".join(sorted(bad))))
common=set.intersection(*flag.values()); P("  四种分数都标出的: %s"%(" ".join(sorted(common)) or "无"))
for s in ("BL3","KL9","KL7","BL12"):
    P("  %-5s 被标出于: %s"%(s,", ".join(n for n in flag if s in flag[n]) or "无"))
with open(O+"/flagged_by_tool.csv","w",newline="",encoding="utf-8") as fh:
    w=csv.writer(fh); w.writerow(["文库"]+[n for n,_ in SCORES])
    for s in sorted(set.union(*flag.values())): w.writerow([s]+[int(s in flag[n]) for n,_ in SCORES])
# ---- 4 四个关注文库的最近邻 ----
P("\n== 4. 四个关注文库在各分数下的同园最近邻及其登记树 ==")
for s in ("BL3","KL9","KL7","BL12"):
    for nm,d in SCORES:
        cand=[t for t in samples if t!=s and meta[t]["garden"]==meta[s]["garden"]]
        best=max(cand,key=lambda t:d[tuple(sorted((s,t)))])
        P("  %-5s(登记 %s) %-24s 最近邻 %-5s(%s) 分数 %.4f"%(s,meta[s]["tree"],nm,best,meta[best]["tree"],d[tuple(sorted((s,best)))]))
# ---- 5 稿件的同株设计范围：困鹿山与邦崴的叶文库 ----
P("\n== 5. 稿件同株设计范围(困鹿山、邦崴两园的叶文库；每棵登记树 3 个文库) ==")
KB=[s for s in samples if meta[s]["garden"] in ("困鹿山","邦崴") and meta[s]["tissue"]=="叶"]
P("  文库数 %d"%len(KB))
ks=[k for k in pairs if scope_ok(k,"困鹿山与邦崴同园叶-叶对") and truth(k,"cor") is not None]
for nm,f in CALL:
    tp=sum(1 for k in ks if truth(k,"cor") and f(k)); fn=sum(1 for k in ks if truth(k,"cor") and not f(k))
    fp=sum(1 for k in ks if not truth(k,"cor") and f(k)); tn=sum(1 for k in ks if not truth(k,"cor") and not f(k))
    P("  判定(对更正标签) %-46s 同树判同 %d / 同树判异 %d / 异树判同 %d / 异树判异 %d"%(nm,tp,fn,fp,tn))
for nm,d in SCORES:
    bad=[]
    for s in KB:
        cand=[t for t in KB if t!=s and meta[t]["garden"]==meta[s]["garden"]]
        best=max(cand,key=lambda t:d[tuple(sorted((s,t)))])
        if lab(best,"reg")!=lab(s,"reg"): bad.append(s)
    P("  叶文库内最近邻不在登记树的 %-24s %d 个: %s"%(nm,len(bad)," ".join(sorted(bad))))
for s in ("BL12",):
    for nm,d in SCORES:
        cand=sorted([t for t in KB if t!=s and meta[t]["garden"]==meta[s]["garden"]],key=lambda t:-d[tuple(sorted((s,t)))])[:2]
        P("  %s 在邦崴叶文库内 %-24s 最近 %s(%s) %.4f ；次近 %s(%s) %.4f"%(s,nm,cand[0],meta[cand[0]]["tree"],d[tuple(sorted((s,cand[0])))],cand[1],meta[cand[1]]["tree"],d[tuple(sorted((s,cand[1])))]))
P("\n完成。产物目录:",O)
