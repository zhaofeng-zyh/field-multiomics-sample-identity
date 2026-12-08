#!/usr/bin/env python3
# 3.2 终表合并与两臂对账：sommer 臂（冻结实现）× direct REML 臂（数值修复，已验证）
import os
import csv, json, math, hashlib
import numpy as np
P=os.path.join(os.environ.get("DATA_DIR", "."), "project/_analysis/23_P3_3.1_3.2_20260902")
def load(p): return {r["feature"]:r for r in csv.DictReader(open(f"{P}/out/{p}"),delimiter="\t")}
som=load("varcomp_main_90obs.tsv"); dr=load("varcomp_directREML_arm.tsv")
tm=load("varcomp_sens_treemean.tsv"); tb=load("varcomp_sens_treebalanced.tsv"); dk=load("varcomp_sens_dropK.tsv")
def num(x):
    try: return float(x)
    except: return float("nan")
feats=list(som)
rows=[]
for fn in feats:
    s=som[fn]; d=dr[fn]
    s_ok = s["ok"]=="TRUE"
    comps=[num(s["Vu"]),num(s["Vt"]),num(s["Ve"])]
    s_div = s_ok and (any(c<0 for c in comps) or any(c>10 for c in comps))
    status = "fit_fail" if not s_ok else ("divergent" if s_div else "ok")
    gap=num(d.get("sommer_ll_gap","nan"))
    rows.append(dict(feature=fn,family=s["family"],
        sommer_status=status, sommer_Vu=s["Vu"],sommer_Vt=s["Vt"],sommer_Ve=s["Ve"],sommer_prop_g=s["prop_g"],
        sommer_boot_ci=f'[{s["ci_lo"]},{s["ci_hi"]}]' if s_ok else "NA",
        direct_ok=d["ok"], direct_Vu=d["Vu"],direct_Vt=d["Vt"],direct_Ve=d["Ve"],direct_prop_g=d["prop_g"],
        direct_p_LRT=d["p_LRT"], direct_q_BH_family=d["q_BH_family"],
        direct_ci_lo=d["ci_lo"],direct_ci_hi=d["ci_hi"],direct_ci_width=d["ci_width"],
        direct_uninformative=d["uninformative"], direct_edge_u=d["edge_u"], direct_edge_t=d["edge_t"],
        direct_boot_n_ok=d["boot_n_ok"], sommer_ll_gap=d.get("sommer_ll_gap","NA"),
        vt_lme4=d["vt_lme4"], ve_lme4=d["ve_lme4"], vt_null_direct=d["vt_null"], ve_null_direct=d["ve_null"],
        prop_g_treemean=tm[fn]["prop_g"], prop_g_treebalanced=tb[fn]["prop_g"], prop_g_dropK=dk[fn]["prop_g"]))
with open(f"{P}/out/varcomp_final_merged.tsv","w") as f:
    w=csv.DictWriter(f,fieldnames=list(rows[0]),delimiter="\t"); w.writeheader(); w.writerows(rows)
# 对账统计
def spear(a,b):
    a=np.array(a); b=np.array(b); m=~(np.isnan(a)|np.isnan(b)); a,b=a[m],b[m]
    ra=np.argsort(np.argsort(a)); rb=np.argsort(np.argsort(b))
    return float(np.corrcoef(ra,rb)[0,1]), int(m.sum())
sane=[r for r in rows if r["sommer_status"]=="ok" and not math.isnan(num(r["sommer_ll_gap"])) and abs(num(r["sommer_ll_gap"]))<0.05]
dp=[abs(num(r["sommer_prop_g"])-num(r["direct_prop_g"])) for r in sane]
lm_dv=[abs(num(r["vt_null_direct"])-num(r["vt_lme4"])) for r in rows if not math.isnan(num(r["vt_lme4"]))]
lm_de=[abs(num(r["ve_null_direct"])-num(r["ve_lme4"])) for r in rows if not math.isnan(num(r["ve_lme4"]))]
allp=[(num(r["direct_prop_g"]),num(r["prop_g_treemean"]),num(r["prop_g_treebalanced"]),num(r["prop_g_dropK"])) for r in rows if r["direct_ok"]=="TRUE"]
A=np.array(allp)
fams=sorted(set(r["family"] for r in rows))
y9={}
for fam in fams:
    rr=[r for r in rows if r["family"]==fam]; n=len(rr)
    bad=set()
    for r in rr:
        if r["direct_ok"]!="TRUE" or r["direct_edge_u"]=="TRUE" or r["direct_uninformative"]=="TRUE": bad.add(r["feature"])
    q05=sum(1 for r in rr if not math.isnan(num(r["direct_q_BH_family"])) and num(r["direct_q_BH_family"])<0.05)
    med=float(np.nanmedian([num(r["direct_prop_g"]) for r in rr]))
    ninf=sum(1 for r in rr if r["direct_uninformative"]=="TRUE"); nedge=sum(1 for r in rr if r["direct_edge_u"]=="TRUE")
    nfail=sum(1 for r in rr if r["direct_ok"]!="TRUE")
    y9[fam]=dict(n=n,fit_fail=nfail,edge_u=nedge,uninformative=ninf,Y9_ratio=round(len(bad)/n,4),n_q05=q05,prop_g_median=round(med,4))
rec=dict(
    n_features=len(rows),
    sommer_status_counts={s:sum(1 for r in rows if r["sommer_status"]==s) for s in ("ok","fit_fail","divergent")},
    arm_agreement=dict(n_sane=len(sane), spearman_prop_g=spear([num(r["sommer_prop_g"]) for r in sane],[num(r["direct_prop_g"]) for r in sane]),
        max_abs_dprop=round(max(dp),6) if dp else None, median_abs_dprop=round(float(np.median(dp)),6) if dp else None),
    lme4_null_check=dict(n=len(lm_dv), max_absdiff_Vt=round(max(lm_dv),6), max_absdiff_Ve=round(max(lm_de),6)),
    sens_spearman=dict(treemean=spear(A[:,0],A[:,1]), treebalanced=spear(A[:,0],A[:,2]), dropK=spear(A[:,0],A[:,3])),
    Y9_by_family_direct=y9)
json.dump(rec,open(f"{P}/out/final_reconciliation.json","w"),ensure_ascii=False,indent=2)
print("[代码统计|可信] 合并终表 %d 特征；sommer状态=%s；两臂 sane 一致性 Spearman=%.4f (n=%d, max|Δprop|=%.4g)；lme4 null 最大差 Vt=%.2e Ve=%.2e"%(
    len(rows),rec["sommer_status_counts"],rec["arm_agreement"]["spearman_prop_g"][0],rec["arm_agreement"]["spearman_prop_g"][1],
    rec["arm_agreement"]["max_abs_dprop"],rec["lme4_null_check"]["max_absdiff_Vt"],rec["lme4_null_check"]["max_absdiff_Ve"]))
print("Y9(direct):",json.dumps(y9,ensure_ascii=False))
print("敏感性 Spearman:",rec["sens_spearman"])
