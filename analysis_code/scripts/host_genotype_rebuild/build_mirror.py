#!/usr/bin/env python3
# 2026-11-14 建立宿主遗传四节重跑用的镜像目录：原分析目录一律不动，复制到镜像后在镜像里改输入、重跑。
import os, shutil, hashlib, io, re, subprocess
A=os.path.join(os.environ.get("DATA_DIR", "."), "project/_analysis")
R=A+"/76_host_genetics_full_swap_20261114"; M=R+"/mirror/_analysis"
D74=A+"/74_tree_genotype_kinship_full_swap_20261114"; D75=A+"/75_A1_series_full_swap_20261114/out"
DIRS=["15_M1M2_run_20260828","22_M2_P3_prep_20260902","23_P3_3.1_3.2_20260902","24_P4_4.1_4.2_20260902","26_permutation_extension_20260903","31_design_requirement_sim_20260904","40_E2_test_20260904"]
os.makedirs(M,exist_ok=True)
for d in DIRS:
    if not os.path.exists(M+"/"+d):
        if d.startswith("15_"):
            os.makedirs(M+"/"+d); shutil.copytree(A+"/"+d+"/out",M+"/"+d+"/out",symlinks=True); shutil.copytree(A+"/"+d+"/scripts",M+"/"+d+"/scripts",symlinks=True,ignore=shutil.ignore_patterns("profiling","figs","__pycache__"))
        else:
            shutil.copytree(A+"/"+d,M+"/"+d,symlinks=True,ignore=shutil.ignore_patterns("_recheck","__pycache__","*.docx"))
os.makedirs(M+"/32_MG2_v05_closure_20260904/out",exist_ok=True)
def sha(p):
    h=hashlib.sha256(); h.update(open(p,"rb").read()); return h.hexdigest()
o15=A+"/15_M1M2_run_20260828/out"; m15=M+"/15_M1M2_run_20260828/out"
shamap={}
for fn in ("tree_geno_71.tsv.gz","K_consensus_71.tsv"):
    old=sha(o15+"/"+fn); shutil.copyfile(D74+"/out_full/out/"+fn, m15+"/"+fn); new=sha(m15+"/"+fn); shamap[old]=new; print(fn,"sha",old[:10],"->",new[:10])
for fn in ("consensus_sites_kept.tsv",):
    shutil.copyfile(D74+"/out_full/out/"+fn, m15+"/"+fn)
shamap[sha(o15+"/K_GL_71.tsv")]="__K_GL_NEW__"
io.open(R+"/sha_map.tsv","w").write("\n".join(k+"\t"+v for k,v in shamap.items())+"\n")
n=0; hits=[]
for root,_,files in os.walk(M):
    for f in files:
        if not f.endswith((".R",".py",".sh")): continue
        p=os.path.join(root,f); s=io.open(p,encoding="utf-8",errors="replace").read(); s0=s
        for d in DIRS+["32_MG2_v05_closure_20260904"]:
            s=s.replace(os.path.join(os.environ.get("DATA_DIR", "."), "project/_analysis/")+d, M+"/"+d).replace("{P}/_analysis/"+d, M+"/"+d).replace("{BASE}/_analysis/"+d, M+"/"+d)
        s=s.replace(os.path.join(os.environ.get("DATA_DIR", "."), "analysis/A1/a1_v8_meta_90.csv"), D74+"/meta_90_fullswap.csv")
        if "/40_E2" in root: s=s.replace(os.path.join(os.environ.get("DATA_DIR", "."), "analysis/A1"), D75)
        for k,v in shamap.items():
            if k in s: hits.append((f,k[:10])); s=s.replace(k,v)
        if s!=s0: io.open(p,"w",encoding="utf-8").write(s); n+=1
print("改写脚本数",n); print("含旧校验值的脚本:",hits)
# 仍指向原分析目录或旧 A1 目录的行
for root,_,files in os.walk(M):
    for f in files:
        if f.endswith((".R",".py",".sh")):
            for i,l in enumerate(io.open(os.path.join(root,f),encoding="utf-8",errors="replace")):
                if ("tea_multiomics/_analysis/" in l and "/76_" not in l and "/74_" not in l and "/75_" not in l) or "data_hub/_analysis/A1" in l:
                    print("残留",os.path.relpath(os.path.join(root,f),M),i+1,l.strip()[:150])
print(subprocess.run(["du","-sh",R],capture_output=True,text=True).stdout.strip())
