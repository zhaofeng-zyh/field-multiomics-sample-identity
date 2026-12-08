#!/usr/bin/env python3
# 任务2.2 (20260828): 树级共识基因型 tree_consensus_geno.py
# 规格: 实现报告 v1.1 冻结 + M2 变更口径 (Y11 共识规则)
# 输入: rna_geno_final.vcf.gz (165样 x 5985位点), 90叶样按 a1_v8 冻结身份归 71 田间树
# 映射口径复用 grm_build_19_71tree.py (ids90_vcfnames.tsv + a1_v8_meta_90.csv 第4列"田间树")
#
# 质检口径 (如实声明): VCF FORMAT=GT:PL:DP:AD, **无 GQ 字段**。
#   替代口径: GQ_derived = 次小PL - 最小PL (bcftools 标准 GQ 定义, 最小PL 已归一为0时即次小PL)。
#   阈值仍按冻结规则: GQ_derived>=20 且 DP>=5。PL 或 DP 缺失(".")时判 QC 不合格(保守)。
#
# 共识规则 (冻结, Y11), 逐位点逐树, 该树叶样 1/2/3 个:
#   - 全部 GT 缺失 -> 缺失
#   - 恰 1 样有 GT: QC(GQ_derived>=20 且 DP>=5) 通过才采纳, 否则缺失
#   - >=2 样有 GT: 某基因型有 >=2 个 QC 通过的支持样 -> 取该共识;
#     否则(两样冲突/三样各异/一致但QC不足2个) -> 缺失
#   GT 归一: 等位排序 ("1/0"=="0/1"), 相位符号 '|' 视同 '/'
import os
import sys, csv, gzip, hashlib, time, argparse
from collections import Counter

BASE = os.path.join(os.environ.get("DATA_DIR", "."), "project/_analysis/74_tree_genotype_kinship_full_swap_20261114/out_full")
VCF  = os.path.join(os.environ.get("DATA_DIR", "."), "analysis/fp/geno_v2/rna_geno_final.vcf.gz")
IDS  = os.path.join(os.environ.get("DATA_DIR", "."), "project/_analysis/15_M1M2_run_20260828/out/ids90_vcfnames.tsv")
META = os.path.join(os.environ.get("DATA_DIR", "."), "project/_analysis/74_tree_genotype_kinship_full_swap_20261114/meta_90_fullswap.csv")
GQ_MIN, DP_MIN = 20, 5

def norm_gt(gt):
    """GT 字符串归一; 含缺失等位返回 None"""
    g = gt.replace("|", "/")
    if "." in g.split("/") or g in (".", "./."):
        return None
    return "/".join(sorted(g.split("/")))

def derive_gq(pl_str):
    """从 PL 派生 GQ: 次小PL - 最小PL; 不可解析返回 None"""
    if pl_str in (".", ""):
        return None
    try:
        pls = sorted(int(x) for x in pl_str.split(","))
    except ValueError:
        return None
    if len(pls) < 2:
        return None
    return pls[1] - pls[0]

def consensus(calls):
    """calls: [(gt_norm或None, gq或None, dp或None), ...] 该树全部叶样
    返回 (共识GT或None, 状态) 状态∈ all_missing/single_pass/single_fail_qc/consensus/conflict/concordant_qc_fail"""
    have = [(g, gq, dp) for g, gq, dp in calls if g is not None]
    if not have:
        return None, "all_missing"
    def qc(gq, dp):
        return gq is not None and dp is not None and gq >= GQ_MIN and dp >= DP_MIN
    if len(have) == 1:
        g, gq, dp = have[0]
        return (g, "single_pass") if qc(gq, dp) else (None, "single_fail_qc")
    # >=2 样有 GT: 统计各基因型的 QC 通过支持数
    sup = Counter(g for g, gq, dp in have if qc(gq, dp))
    best = sup.most_common()
    if best and best[0][1] >= 2:
        # 与1:1冲突->缺失对称口径一致, 不得按列序任意取先出现者
        if len(best) > 1 and best[1][1] == best[0][1]:
            return None, "conflict"
        return best[0][0], "consensus"
    # 无共识: 区分"基因型层面冲突" vs "一致但QC不足"
    if len(set(g for g, _, _ in have)) > 1:
        return None, "conflict"
    return None, "concordant_qc_fail"

def selftest():
    """3 个手工构造的边界用例断言 (+2 个补充)"""
    cases = [
        ("单样低GQ(GQ=10,DP=50)->缺失", [("0/1", 10, 50)], (None, "single_fail_qc")),
        ("2:1冲突(两0/1过QC,一1/1过QC)->共识0/1", [("0/1", 99, 30), ("0/1", 40, 12), ("1/1", 99, 30)], ("0/1", "consensus")),
        ("全缺失->缺失", [(None, None, None), (None, None, None), (None, None, None)], (None, "all_missing")),
        ("补充:1:1两样冲突->缺失", [("0/0", 99, 30), ("1/1", 99, 30)], (None, "conflict")),
        ("补充:两样一致但其一DP=3不过QC->缺失", [("0/1", 99, 3), ("0/1", 99, 30)], (None, "concordant_qc_fail")),
        ("F1:2:2平票(两0/0过QC vs 两1/1过QC)->缺失", [("0/0", 99, 30), ("0/0", 50, 20), ("1/1", 99, 30), ("1/1", 50, 20)], (None, "conflict")),
    ]
    ok = 0
    for name, calls, exp in cases:
        got = consensus(calls)
        status = "PASS" if got == exp else f"FAIL got={got} exp={exp}"
        print(f"[selftest] {name}: {status}")
        ok += got == exp
    print(f"[selftest] {ok}/{len(cases)} 通过")
    return ok == len(cases)

def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--max-sites", type=int, default=0, help="小样本测试: 只处理前 N 位点 (0=全量)")
    ap.add_argument("--out-prefix", default="tree_geno_71", help="输出前缀 (落 out/)")
    ap.add_argument("--selftest", action="store_true")
    a = ap.parse_args()
    if a.selftest:
        sys.exit(0 if selftest() else 1)

    t0 = time.time()
    # 样->树映射 (口径同 grm_build_19_71tree.py)
    rows = [l.rstrip("\n").split("\t") for l in open(IDS)][1:]
    assert len(rows) == 90, f"ids90 行数={len(rows)}"
    meta_ids = [r[0] for r in rows]
    vcfname = {r[0]: r[1] for r in rows}
    m = {r[0]: (r[1], r[3]) for r in list(csv.reader(open(META)))[1:]}
    assert all(i in m for i in meta_ids)
    trees90 = [m[i][1] for i in meta_ids]
    utrees = sorted(set(trees90))
    assert len(utrees) == 71, f"唯一树={len(utrees)}"
    tree_samples = {t: [vcfname[i] for i, tt in zip(meta_ids, trees90) if tt == t] for t in utrees}
    nl_dist = sorted(Counter(len(v) for v in tree_samples.values()).items())
    print(f"[map] 90叶样 -> 71树, 每树叶样数分布={nl_dist}")

    OUT_M = f"{BASE}/out/{a.out_prefix}.tsv.gz"
    OUT_T = f"{BASE}/out/{a.out_prefix}_stats_per_tree.tsv"
    OUT_S = f"{BASE}/out/{a.out_prefix}_stats_per_site.tsv"

    # 逐行流式解析 VCF
    tstat = {t: Counter() for t in utrees}   # 逐树状态计数
    site_rows = []
    n_site = 0
    fh = gzip.open(VCF, "rt")
    wm = gzip.open(OUT_M, "wt")
    col_idx = None
    for line in fh:
        if line.startswith("##"):
            continue
        p = line.rstrip("\n").split("\t")
        if line.startswith("#CHROM"):
            smp = p[9:]
            assert len(smp) == 165, f"VCF样本数={len(smp)}"
            name2col = {s: j for j, s in enumerate(smp)}
            missing_in_vcf = [vcfname[i] for i in meta_ids if vcfname[i] not in name2col]
            assert not missing_in_vcf, f"VCF缺样本: {missing_in_vcf}"
            col_idx = {t: [name2col[s] for s in ss] for t, ss in tree_samples.items()}
            wm.write("CHROM\tPOS\tREF\tALT\t" + "\t".join(utrees) + "\n")
            continue
        assert col_idx is not None
        n_site += 1
        if a.max_sites and n_site > a.max_sites:
            n_site -= 1
            break
        fmt = p[8].split(":")
        iGT, iPL, iDP = fmt.index("GT"), fmt.index("PL"), fmt.index("DP")
        fields = p[9:]
        out_gts, n_miss_tree = [], 0
        for t in utrees:
            calls = []
            for j in col_idx[t]:
                sub = fields[j].split(":")
                g = norm_gt(sub[iGT])
                gq = derive_gq(sub[iPL]) if len(sub) > iPL else None
                try:
                    dp = int(sub[iDP]) if len(sub) > iDP and sub[iDP] != "." else None
                except ValueError:
                    dp = None
                calls.append((g, gq, dp))
            cg, st = consensus(calls)
            tstat[t][st] += 1
            out_gts.append(cg if cg is not None else "./.")
            n_miss_tree += cg is None
        wm.write("\t".join(p[0:2] + [p[3], p[4]] + out_gts) + "\n")
        site_rows.append((p[0], p[1], n_miss_tree))
    fh.close(); wm.close()

    # 逐树统计
    with open(OUT_T, "w") as w:
        w.write("tree\tn_leaf\tn_sites\tretained\tmissing\tmissing_rate\tconflict\tconflict_rate\tall_missing\tsingle_fail_qc\tconcordant_qc_fail\n")
        for t in utrees:
            c = tstat[t]
            ret = c["single_pass"] + c["consensus"]
            miss = n_site - ret
            w.write(f"{t}\t{len(tree_samples[t])}\t{n_site}\t{ret}\t{miss}\t{miss/n_site:.4f}\t"
                    f"{c['conflict']}\t{c['conflict']/n_site:.4f}\t{c['all_missing']}\t{c['single_fail_qc']}\t{c['concordant_qc_fail']}\n")
    with open(OUT_S, "w") as w:
        w.write("CHROM\tPOS\tn_tree_missing\tn_tree_called\n")
        for ch, pos, nm in site_rows:
            w.write(f"{ch}\t{pos}\t{nm}\t{71-nm}\n")

    rets = sorted(tstat[t]["single_pass"] + tstat[t]["consensus"] for t in utrees)
    med = rets[len(rets)//2]
    worst = min(utrees, key=lambda t: tstat[t]["single_pass"] + tstat[t]["consensus"])
    worst_ret = tstat[worst]["single_pass"] + tstat[worst]["consensus"]
    print(f"[done] 位点={n_site} 树=71 用时={time.time()-t0:.1f}s")
    print(f"[done] 逐树保留位点: 中位={med} 最低={worst}({worst_ret}) 最高={rets[-1]}")
    print(f"[done] WROTE {OUT_M}")
    print(f"[done] WROTE {OUT_T}")
    print(f"[done] WROTE {OUT_S}")

if __name__ == "__main__":
    main()
