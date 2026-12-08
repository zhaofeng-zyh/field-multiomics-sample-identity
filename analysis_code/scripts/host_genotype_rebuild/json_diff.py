#!/usr/bin/env python3
# 展平 JSON 后列出新旧不同的键（跳过路径、时间、sha 一类）
import os
import json,sys,re
A=os.path.join(os.environ.get("DATA_DIR", "."), "project/_analysis"); M=A+"/76_host_genetics_full_swap_20261114/mirror/_analysis"
def flat(o,p=""):
    if isinstance(o,dict):
        for k,v in o.items(): yield from flat(v,p+"/"+str(k))
    elif isinstance(o,list):
        if len(o)<=8 and all(not isinstance(x,(dict,list)) for x in o): yield p,json.dumps(o,ensure_ascii=False)
        else:
            for i,v in enumerate(o): yield from flat(v,p+"[%d]"%i)
    else: yield p,json.dumps(o,ensure_ascii=False)
skip=re.compile(r"sha|time|date|path|node|host|wall|elapsed|script|file|用时|版本|version|seed",re.I)
for f in sys.argv[1:]:
    try: a=dict(flat(json.load(open(A+"/"+f)))); b=dict(flat(json.load(open(M+"/"+f))))
    except Exception as e: print("##",f,"读取失败",e); continue
    d=[(k,a.get(k),b.get(k)) for k in sorted(set(a)|set(b)) if a.get(k)!=b.get(k) and not skip.search(k) and "/data/" not in str(a.get(k)) and os.path.join(os.environ.get("DATA_DIR", "."), "scratch") not in str(b.get(k))]
    print("##",f,"不同的键",len(d),"/",len(set(a)|set(b)))
    for k,x,y in d[:45]: print("  ",k[-90:],":",str(x)[:50],"→",str(y)[:50])
