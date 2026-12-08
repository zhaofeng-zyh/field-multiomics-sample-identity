#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""P6 独立复核：P(ID) / P(ID)sib —— 生成者≠复核者（见说明）。

目的：主分析 `_analysis/28_M1_PID_20260903/calc_pid.py` 给出 P(ID)sib≈10^-1801.7，
与 2026-08-28 任务 1.5 `pid_report.py` 的 10^-624.84 冲突。本脚本对同一 VCF
同时实现两套公式、两种样本范围，并施加**可机检的不变量断言**，定出哪一个是对的。

不变量（决定性判据）：对每个位点，P(ID)sib_l >= P(ID)_l 恒成立
  —— 全同胞按血缘共享等位基因，其基因型相同的概率不可能低于两个随机个体。
  累乘后同样必须 log10 P(ID)sib >= log10 P(ID)。

公式：
  P(ID)_l    = Σ_i f_i^2，f = HWE 基因型频率 (p^2, 2pq, q^2)
             = Σ p_i^4 + Σ_{i<j} (2 p_i p_j)^2   （两式对双等位恒等，脚本内断言）
  Waits et al. 2001 (Mol Ecol 10:249-256):
    P(ID)sib_l = 0.25 + 0.5*S2 + 0.5*S2^2 - 0.25*S4   [WAITS]
  主分析实现（系数在第 3/4 项互换）:
    P(ID)sib_l = 0.25 + 0.5*S2 + 0.25*S2^2 - 0.5*S4   [COORD]
  其中 S2 = Σ p_i^2, S4 = Σ p_i^4
"""
import gzip, sys, math, argparse

ap = argparse.ArgumentParser()
ap.add_argument("vcf")
ap.add_argument("--ids90", required=True, help="ids90_vcfnames.tsv (meta_id\\tvcf_name)")
args = ap.parse_args()

ids90 = set()
with open(args.ids90) as f:
    for i, line in enumerate(f):
        if i == 0:
            continue
        p = line.rstrip("\n").split("\t")
        if len(p) >= 2 and p[1]:
            ids90.add(p[1])

samples = None
recs = []          # (chrom,pos, gt_list)
with gzip.open(args.vcf, "rt") as fh:
    for line in fh:
        if line.startswith("##"):
            continue
        f = line.rstrip("\n").split("\t")
        if line.startswith("#CHROM"):
            samples = f[9:]
            continue
        fmt = f[8].split(":")
        gi = fmt.index("GT")
        recs.append((f[0], f[1], f[4], [s.split(":")[gi] for s in f[9:]]))

idx90 = [i for i, s in enumerate(samples) if s in ids90]
print(f"[代码统计|可信] VCF 位点行数 = {len(recs)}  样本列数 = {len(samples)}")
print(f"[代码统计|可信] ids90 命中列数 = {len(idx90)} / 名单 {len(ids90)}")


def allele_freq(gts, idx=None):
    a = b = 0
    it = gts if idx is None else (gts[i] for i in idx)
    for g in it:
        g = g.replace("|", "/")
        parts = g.split("/")
        if len(parts) != 2 or "." in parts:
            continue
        for v in parts:
            if v == "0":
                a += 1
            elif v == "1":
                b += 1
    n = a + b
    return (b / n if n else None), n // 2


def pid_locus(p, q):
    f = (p * p, 2 * p * q, q * q)
    v1 = sum(x * x for x in f)
    v2 = p ** 4 + q ** 4 + (2 * p * q) ** 2
    assert abs(v1 - v2) < 1e-12, "两种 P(ID) 写法不等价——公式实现有误"
    return v1


def sib_waits(p, q):
    S2 = p * p + q * q
    S4 = p ** 4 + q ** 4
    return 0.25 + 0.5 * S2 + 0.5 * S2 * S2 - 0.25 * S4


def sib_coord(p, q):
    S2 = p * p + q * q
    S4 = p ** 4 + q ** 4
    return 0.25 + 0.5 * S2 + 0.25 * S2 * S2 - 0.5 * S4


def run(scope_name, idx, min_called):
    lp = ls_w = ls_c = 0.0
    used = skip_mono = skip_low = 0
    viol_w = viol_c = 0
    per = []
    for chrom, pos, alt, gts in recs:
        if "," in alt:
            continue
        p_alt, ncall = allele_freq(gts, idx)
        if p_alt is None:
            skip_mono += 1
            continue
        if ncall < min_called:
            skip_low += 1
            continue
        q = p_alt
        p = 1 - q
        if p <= 0 or q <= 0:
            skip_mono += 1
            continue
        a = pid_locus(p, q)
        w = sib_waits(p, q)
        c = sib_coord(p, q)
        if w < a - 1e-12:
            viol_w += 1
        if c < a - 1e-12:
            viol_c += 1
        lp += math.log10(a)
        ls_w += math.log10(w)
        ls_c += math.log10(c)
        used += 1
        per.append((a, w))
    print(f"\n===== 范围: {scope_name}  (min_called={min_called}) =====")
    print(f"[代码统计|可信] 计入位点 = {used}；剔除单态/全缺 = {skip_mono}；剔除低调用 = {skip_low}")
    print(f"[代码统计|可信] log10 P(ID)          = {lp:.4f}")
    print(f"[代码统计|可信] log10 P(ID)sib WAITS = {ls_w:.4f}")
    print(f"[代码统计|可信] log10 P(ID)sib COORD = {ls_c:.4f}")
    print(f"[不变量] 位点级 P(ID)sib < P(ID) 的违例数：WAITS={viol_w}  COORD={viol_c}  (应为 0)")
    print(f"[不变量] 全局 log10 P(ID)sib >= log10 P(ID)：WAITS={'PASS' if ls_w >= lp else 'FAIL'}  "
          f"COORD={'PASS' if ls_c >= lp else 'FAIL'}")
    # 达阈所需位点数（用 WAITS 正确式，按信息量从高到低）
    per.sort(key=lambda x: x[1])
    out = {}
    for thr in (1e-2, 1e-3, 1e-4):
        c = 0.0
        lt = math.log10(thr)
        hit = None
        for i, (_, w) in enumerate(per, 1):
            c += math.log10(w)
            if c < lt:
                hit = i
                break
        out[thr] = hit
        print(f"[代码统计|可信] 达到 P(ID)sib < {thr:g} 需最有信息位点数 = {hit}")
    return used, lp, ls_w, ls_c


run("165 全库（主分析 calc_pid.py 口径）", None, 20)
run("90 叶（任务1.5 pid_report.py / 冻结预注册口径）", idx90, 1)
