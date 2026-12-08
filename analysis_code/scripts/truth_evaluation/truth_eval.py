#!/usr/bin/env python3
# 2026-11-14 补强第 4 项评估：真值 = 回访挂牌取样的树（文库名前缀），不依赖 2023 年登记，也不依赖任何指纹工具。
# 事后探索性分析。数字全部由本脚本计算。
import csv, os, itertools, statistics, math
D=os.path.join(os.environ.get("DATA_DIR", "."), "project/_analysis/72_truth_sensitivity_specificity_20261114"); R=D+"/run"; O=R+"/eval"; os.makedirs(O,exist_ok=True)
out=open(O+"/summary.txt","w",encoding="utf-8")
def P(*a):
    s=" ".join(str(x) for x in a); print(s); out.write(s+"\n")
rn={}; ns={}
for line in open(R+"/joint/gtcheck.txt"):
    if not line.startswith("DCv2"): continue
    p=line.rstrip("\n").split("\t"); k=tuple(sorted((p[1],p[2]))); comp=int(p[5]); rn[k]=int(p[6])/comp if comp else float("nan"); ns[k]=comp
so={}
for x in csv.DictReader(open(R+"/som/rel.pairs.tsv"),delimiter="\t"):
    so[tuple(sorted((x["#sample_a"],x["sample_b"])))]=float(x["relatedness"])
nc={}; ncm={}
for line in open(R+"/ncm/ncm_all.txt"):
    p=line.rstrip("\n").split("\t")
    if len(p)<4: continue
    k=tuple(sorted((p[0].replace(".vcf",""),p[2].replace(".vcf","")))); nc[k]=float(p[3]); ncm[k]=(p[1]=="matched")
allS=sorted(set(s for k in rn for s in k)); assert len(allS)==75, len(allS)
DNA=[s for s in allS if s.startswith(("KLS-","BW-"))]; RNA=[s for s in allS if s.startswith("KL") and not s.startswith("KLS-")]
assert len(DNA)==60 and len(RNA)==15
for nm,d in (("rnafp",rn),("somalier",so),("NGSCheckMate",nc)):
    miss=[k for k in itertools.combinations(allS,2) if tuple(sorted(k)) not in d]; assert not miss,(nm,len(miss),miss[:3])
def tree(s): return "-".join(s.split("-")[:2])       # KLS-2-1-B -> KLS-2
def leaf(s): return "-".join(s.split("-")[:3])       # KLS-2-1
def garden(s): return s.split("-")[0]
SC=[("rnafp_一致度",rn),("somalier_relatedness",so),("NGSCheckMate_相关系数",nc)]
CALL=[("rnafp(一致度≥0.88 且位点≥500)",lambda k: rn[k]>=0.88 and ns[k]>=500),("somalier(relatedness≥0.8)",lambda k: so[k]>=0.8),("NGSCheckMate(自带模型)",lambda k: ncm[k])]
def auc(pos,neg):
    allv=sorted([(v,1) for v in pos]+[(v,0) for v in neg]); r=0.0; i=0; n=len(allv)
    while i<n:
        j=i
        while j<n and allv[j][0]==allv[i][0]: j+=1
        r+=((i+1+j)/2.0)*sum(1 for q in range(i,j) if allv[q][1]==1); i=j
    return (r-len(pos)*(len(pos)+1)/2.0)/(len(pos)*len(neg))
def wilson(x,n):
    if n==0: return (float("nan"),float("nan"))
    z=1.959964; p=x/n; den=1+z*z/n; c=(p+z*z/(2*n))/den; h=z*math.sqrt(p*(1-p)/n+z*z/(4*n*n))/den
    return (max(0,c-h),min(1,c+h))
P("联合分型位点比较数(rnafp 一臂) 最小 %d 最大 %d"%(min(ns.values()),max(ns.values())))
# ---- A. DNA 对 DNA ----
P("\n== A. DNA 对 DNA：60 个回访文库，同园文库对 ==")
dp=[tuple(sorted(k)) for k in itertools.combinations(DNA,2) if garden(k[0])==garden(k[1])]
scopes={"全部同树对":lambda k: True, "仅不同叶片之间的同树对(去掉同一叶片的技术重复对)":lambda k: not (tree(k[0])==tree(k[1]) and leaf(k[0])==leaf(k[1]))}
rowsA=[]
for sn,sf in scopes.items():
    ks=[k for k in dp if sf(k)]
    pos=[k for k in ks if tree(k[0])==tree(k[1])]; neg=[k for k in ks if tree(k[0])!=tree(k[1])]
    P("  范围: %s  同树对 %d 异树对 %d"%(sn,len(pos),len(neg)))
    for nm,d in SC:
        a=auc([d[k] for k in pos],[d[k] for k in neg]); mn=min(d[k] for k in pos); mx=max(d[k] for k in neg)
        P("    %-24s AUC %.5f 同树最小 %.4f 异树最大 %.4f"%(nm,a,mn,mx)); rowsA.append([sn,nm,len(pos),len(neg),"%.5f"%a,"%.4f"%mn,"%.4f"%mx])
    for nm,f in CALL:
        tp=sum(1 for k in pos if f(k)); fp=sum(1 for k in neg if f(k)); l1,h1=wilson(tp,len(pos)); l2,h2=wilson(len(neg)-fp,len(neg))
        P("    %-30s 灵敏度 %d/%d = %.4f (95%% 区间 %.4f–%.4f)  特异度 %d/%d = %.4f (%.4f–%.4f)"%(nm,tp,len(pos),tp/len(pos),l1,h1,len(neg)-fp,len(neg),(len(neg)-fp)/len(neg),l2,h2))
        rowsA.append([sn,nm,tp,len(pos),len(neg)-fp,len(neg),""])
csv.writer(open(O+"/A_dna_dna.csv","w",newline="",encoding="utf-8")).writerows(rowsA)
for g in ("KLS","BW"):
    for nm,d in SC:
        neg=[d[k] for k in dp if garden(k[0])==g and tree(k[0])!=tree(k[1])]; pos=[d[k] for k in dp if garden(k[0])==g and tree(k[0])==tree(k[1])]
        P("  园 %-3s %-24s 同树 %.4f–%.4f  异树 %.4f–%.4f"%(g,nm,min(pos),max(pos),min(neg),max(neg)))
# ---- B. 人为互换（穷举，不抽样）----
P("\n== B. 人为互换：改标后，按‘到各树其余文库分数的中位数，标签树不是最高即标出’判定 ==")
def flagged(s,label,libs,d):
    best=None; bv=None
    for t in sorted(set(label[x] for x in libs)):
        vals=[d[tuple(sorted((s,x)))] for x in libs if x!=s and label[x]==t]
        if not vals: continue
        m=statistics.median(vals)
        if bv is None or m>bv: bv=m; best=t
    return best!=label[s]
designs={"每树 6 个文库(全部)":DNA, "每树 3 个文库(叶1的A、B重复与叶2的A重复，仿 RNA 设计)":[s for s in DNA if s.endswith(("-1-A","-1-B","-2-A"))]}
rowsB=[]
for dn,libs in designs.items():
    P("  设计: %s  文库 %d"%(dn,len(libs)))
    for nm,d in SC:
        base={s:tree(s) for s in libs}
        fp0=sum(1 for s in libs if flagged(s,base,[x for x in libs if garden(x)==garden(s)],d))
        # 互换：同园不同树的两个文库交换标签
        nsw=det=both=0; collat=0; nother=0
        for a,b in itertools.combinations(libs,2):
            if garden(a)!=garden(b) or tree(a)==tree(b): continue
            lab=dict(base); lab[a],lab[b]=base[b],base[a]; G=[x for x in libs if garden(x)==garden(a)]
            fa=flagged(a,lab,G,d); fb=flagged(b,lab,G,d); nsw+=1; det+=fa+fb; both+=(fa and fb)
            for x in G:
                if x in (a,b): continue
                nother+=1; collat+=flagged(x,lab,G,d)
        # 单向改标：一个文库改到同园另一棵树
        nmv=dmv=0
        for a in libs:
            for t in sorted(set(tree(x) for x in libs if garden(x)==garden(a))):
                if t==tree(a): continue
                lab=dict(base); lab[a]=t; G=[x for x in libs if garden(x)==garden(a)]
                nmv+=1; dmv+=flagged(a,lab,G,d)
        P("    %-24s 未改标时误标 %d/%d ；互换 %d 组: 被换文库标出 %d/%d = %.4f，两个都标出 %d/%d ，未被换文库被连带标出 %d/%d = %.4f ；单向改标标出 %d/%d = %.4f"%(nm,fp0,len(libs),nsw,det,2*nsw,det/(2*nsw),both,nsw,collat,nother,collat/nother,dmv,nmv,dmv/nmv))
        rowsB.append([dn,nm,fp0,len(libs),nsw,det,both,collat,nother,dmv,nmv])
csv.writer(open(O+"/B_swaps.csv","w",newline="",encoding="utf-8")).writerows([["设计","分数","未改标误标","文库数","互换组数","被换文库标出","两个都标出","连带标出","未被换文库人次","单向改标标出","单向改标次数"]]+rowsB)
# ---- C. 困鹿山 RNA 对 DNA ----
P("\n== C. 困鹿山 15 个 RNA 叶文库对回访 DNA：到每棵回访树 6 个 DNA 文库分数的中位数，最高者为最近树 ==")
import collections
FT=os.path.join(os.environ.get("DATA_DIR", "."), "metadata/冻结映射表_canonical_v5_20260718.csv")
reg={x["原始样本ID"]:x["第一手田间树_20260716"].strip() for x in csv.DictReader(open(FT,encoding="utf-8-sig")) if x["组学"]=="转录组"}
KT=sorted(set(tree(s) for s in DNA if garden(s)=="KLS"))
rowsC=[]
for s in sorted(RNA,key=lambda x:int(x[2:])):
    r=reg[s].replace("K-田间树","KLS-"); line=[s,r]
    for nm,d in SC:
        med={t:statistics.median(d[tuple(sorted((s,x)))] for x in DNA if tree(x)==t) for t in KT}
        o=sorted(med,key=lambda t:-med[t]); line+=[o[0],"%.4f"%med[o[0]],"%.4f"%(med[o[0]]-med[o[1]])]
    line.append("一致" if len(set(line[2::3]))==1 else "不一致"); rowsC.append(line)
    P("  %-5s 登记 %-6s | rnafp %s %s 余量 %s | somalier %s %s 余量 %s | NGSCheckMate %s %s 余量 %s | 三工具 %s"%tuple(line))
csv.writer(open(O+"/C_kls_rna_dna.csv","w",newline="",encoding="utf-8")).writerows([["文库","登记树","rnafp最近树","rnafp中位分数","rnafp余量","somalier最近树","somalier中位分数","somalier余量","ncm最近树","ncm中位分数","ncm余量","三工具是否一致"]]+rowsC)
P("  三工具最近树一致的文库 %d/15；最近树与登记树不同的文库(rnafp): %s"%(sum(1 for l in rowsC if l[-1]=="一致")," ".join(l[0] for l in rowsC if l[2]!=l[1])))
for nm,f in CALL:
    c=collections.Counter()
    for s in RNA:
        for x in DNA:
            if garden(x)!="KLS": continue
            k=tuple(sorted((s,x))); c[f(k)]+=1
    P("  RNA–DNA 文库对按 %-30s 判同 %d / 判异 %d"%(nm,c[True],c[False]))
P("\n完成。产物目录:",O)
