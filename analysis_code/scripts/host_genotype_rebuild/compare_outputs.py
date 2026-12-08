#!/usr/bin/env python3
# 2026-11-14 逐文件比较镜像目录（三处更正重跑）与原分析目录的文本输出：列出有变化的文件、变化的数值单元格数和最大相对变化。
import os, sys, re, io
A=os.path.join(os.environ.get("DATA_DIR", "."), "project/_analysis"); M=A+"/76_host_genetics_full_swap_20261114/mirror/_analysis"
num=re.compile(r"^-?\d+(\.\d+)?([eE][-+]?\d+)?$")
def cells(p):
    try: txt=io.open(p,encoding="utf-8",errors="replace").read()
    except Exception: return None
    return [re.split(r"[\t,]",l) for l in txt.split("\n")]
rows=[]
for d in sorted(os.listdir(M)):
    for root,_,files in os.walk(os.path.join(M,d)):
        for f in sorted(files):
            if not f.endswith((".tsv",".csv",".txt",".json")): continue
            new=os.path.join(root,f); old=new.replace(M,A)
            if not os.path.exists(old): rows.append((os.path.relpath(new,M),"新增","","")); continue
            if os.path.getsize(new)>20e6: continue
            if open(new,"rb").read()==open(old,"rb").read(): continue
            a=cells(old); b=cells(new); nchg=0; mx=0.0; tot=0
            if a is None or b is None or len(a)!=len(b): rows.append((os.path.relpath(new,M),"行数不同","%s→%s"%(len(a or []),len(b or [])),"")); continue
            for ra,rb in zip(a,b):
                for x,y in zip(ra,rb):
                    if num.match(x.strip()) and num.match(y.strip()):
                        tot+=1; u=float(x); v=float(y)
                        if u!=v: nchg+=1; mx=max(mx,abs(v-u)/max(abs(u),1e-9))
            rows.append((os.path.relpath(new,M),"有变化","%d/%d"%(nchg,tot),"%.4g"%mx))
out=A+"/76_host_genetics_full_swap_20261114/compare_outputs.tsv"
io.open(out,"w",encoding="utf-8").write("文件\t状态\t变化的数值单元格/全部数值单元格\t最大相对变化\n"+"\n".join("\t".join(r) for r in rows)+"\n")
print("有差异或新增的文件 %d 个 → %s"%(len(rows),out))
for r in rows: print("\t".join(r))
