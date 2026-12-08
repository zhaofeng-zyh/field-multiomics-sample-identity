#!/usr/bin/env python3
"""Stage6 v2：Wilson CI + 随机效应元分析（DerSimonian-Laird），实现预注册 §5 的 S1/S2/S3
与附录 A5 的 S4（仅用 lineage=v3 重算）+ 血统分桶报告。

为什么重写：`s6_meta.py` 的 docstring 写着「含预注册的 S1/S2/S3 敏感性」，
但全文 47 行里**没有任何一处实现**（2026-09-07 核实）。预注册 §5 要求三项与主结果并列报告，
且「不得只报有利的一侧」，故必须补齐。

预注册 §5 原文：
  S1：仅用 run/组 ≥3 的项目重算合并流行率（母文件标准为 ≥2）
  S2：按物种去重（每物种取组数最多的一个项目）后重算
  S3：剔除处理组数被封顶（即原组数 >100）的项目后重算

用法：s6_meta_v2.py <triangle.tsv> <e1_sampling.tsv> <e1_species.tsv> <out.md>
"""
import os
import sys, csv, math, collections

# 正态 97.5% 分位。用 1.96 会与 metafor(1.959964) 在 CI 第 6 位起分歧——
# 数值无实质影响，但没有理由保留这一不一致。
Z975 = 1.959963984540054

def wilson(k, n, z=Z975):
    if n == 0: return (0.0, 0.0, 0.0)
    p = k/n; d = 1+z*z/n
    c = (p + z*z/(2*n))/d
    h = z*math.sqrt(p*(1-p)/n + z*z/(4*n*n))/d
    return p, max(0.0, c-h), min(1.0, c+h)

def dl(ks, ns):
    """DerSimonian-Laird 随机效应（logit 尺度，0.5 连续性校正）"""
    ys, vs = [], []
    for k, n in zip(ks, ns):
        if n == 0: continue
        a, b = k + 0.5, n - k + 0.5
        ys.append(math.log(a/b)); vs.append(1/a + 1/b)
    if len(ys) < 2: return (None,)*6
    w = [1/v for v in vs]
    fixed = sum(wi*yi for wi, yi in zip(w, ys))/sum(w)
    Q = sum(wi*(yi-fixed)**2 for wi, yi in zip(w, ys)); df = len(ys)-1
    C = sum(w) - sum(wi*wi for wi in w)/sum(w)
    tau2 = max(0.0, (Q-df)/C) if C > 0 else 0.0
    w2 = [1/(v+tau2) for v in vs]
    mu = sum(wi*yi for wi, yi in zip(w2, ys))/sum(w2)
    se = math.sqrt(1/sum(w2))
    inv = lambda x: 1/(1+math.exp(-x))
    I2 = max(0.0, (Q-df)/Q*100) if Q > 0 else 0.0
    return inv(mu), inv(mu-Z975*se), inv(mu+Z975*se), I2, Q, df

def block(title, per, note=""):
    """对给定的 {项目: [n,k,s]} 出一段报告"""
    out = [f"### {title}"]
    if note: out.append(note)
    if not per:
        out.append("（无合格项目）"); return out, None
    out.append("| 项目 | 可判run | 主判据命中 | 率 | Wilson 95%CI | 严判据命中 |")
    out.append("|---|---|---|---|---|---|")
    ks, ns = [], []
    for a in sorted(per):
        n, k, s = per[a]; p, lo, hi = wilson(k, n)
        out.append(f"| {a} | {n} | {k} | {p*100:.2f}% | [{lo*100:.2f}%, {hi*100:.2f}%] | {s} |")
        ks.append(k); ns.append(n)
    res = None
    if len(ks) >= 2:
        m, lo, hi, I2, Q, df = dl(ks, ns)
        if m is not None:
            res = (sum(ks), sum(ns), m, lo, hi, I2)
            #   划了等号 —— 12/2816 的粗率是 0.426%，DL 合并值是 0.73%，二者不是一回事
            #   （DL 按项目内方差加权，小项目权重被抬高）。等号会让读者以为 0.73% 可由
            #   12/2816 直接除得，从而无法复核，也误导结论。故拆成两个独立陈述。
            _crude = (sum(ks) / sum(ns) * 100) if sum(ns) else float("nan")
            out.append(f"\n**命中/可判** {sum(ks)}/{sum(ns)}（粗率 {_crude:.3f}%，非合并估计）；"
                       f"**合并（随机效应 DL）= {m*100:.2f}%** "
                       f"[{lo*100:.2f}%, {hi*100:.2f}%]，I²={I2:.1f}%，Q={Q:.2f}(df={df})")
            if lo <= 0.0001:
                out.append("> ⚠ 合并率 95%CI 下界触及 0 ⇒ 按预注册 §5，H1 被证伪")
            if I2 > 75:
                out.append("> ⚠ I²>75%：异质性过高，按预注册 §5 只能报「部分项目存在」，不得写成普遍现象")
    else:
        out.append(f"\n（项目数 {len(ks)} < 2，不做元分析）")
    return out, res

LO, HI, COH = 0.85, 0.93, 0.93
BOUNDR = float(os.environ.get('E1_BOUNDARY_RADIUS', '0.001'))

def main(tri, samp, spec, out, manifest=os.path.join(os.environ.get("DATA_DIR", "."), 'project/_analysis/43_E1_pipeline_20260905/e1_runs.tsv')):
    rows = list(csv.DictReader(open(tri, encoding='utf-8'), delimiter='\t'))
    smp = {r['bioproject']: r for r in csv.DictReader(open(samp, encoding='utf-8'), delimiter='\t')}
    sp  = {r['bioproject']: r['species'] for r in csv.DictReader(open(spec, encoding='utf-8'), delimiter='\t')}
    #   所以 s5 里那条"边界态单列、不计入确定性判读"的政策**从未在元分析中落实**。
    #   边界态的成因是三个判据都对连续量做硬阈值二分，落在阈值邻域的 run 判读极不稳定
    #   （实测 panel 串行↔并行仅 0.000128 的扰动就能让一个配对跨过 0.93）。
    # 口径（必须与报告文字一致）：
    #   · 主结果与 S1–S4 一律按**原始规则命中**计（含边界态）——这是预注册定义，不因边界标注而改变；
    #   · 另出一个**审计子集**：同步从分子与分母中剔除全部边界态 run。
    #     也**不能**把审计子集当成总体结论的替代——它是条件子集，只用于判断结论稳健性。
    if rows and 'boundary' not in rows[0]:
        sys.exit("FATAL 三角签名表缺 boundary 列 —— 请用当前版本的 s5_triangle.py 重跑")
    per = collections.defaultdict(lambda: [0, 0, 0])
    per_nb = collections.defaultdict(lambda: [0, 0, 0])   # 剔除边界态后的审计子集
    for r in rows:
        a = r['bioproject']; per[a][0] += 1
        per[a][1] += int(r['main']); per[a][2] += int(r['strict'])
        if int(r.get('boundary', 0)) == 0:
            per_nb[a][0] += 1
            per_nb[a][1] += int(r['main']); per_nb[a][2] += int(r['strict'])
    per = dict(per); per_nb = dict(per_nb)
    nb_tot = sum(v[0] for v in per_nb.values()); nb_hit = sum(v[1] for v in per_nb.values())
    b_tot = sum(v[0] for v in per.values()) - nb_tot
    b_hit = sum(v[1] for v in per.values()) - nb_hit

    L = ["# E1 多项目流行率：主结果与预注册敏感性分析", "",
         f"输入：三角签名表 `{tri}`；抽样表 `{samp}`；物种表 `{spec}`", ""]
    # 预注册附录 A5：必须按 lineage 分桶如实报告两类各自的数量与占比
    lin = collections.Counter(r.get('lineage', 'unknown') for r in rows)
    tl = sum(lin.values())
    linhit = collections.Counter()
    for r in rows:
        if int(r['main']): linhit[r.get('lineage', 'unknown')] += 1
    L += ["## 产物血统分桶（预注册附录 A5）", "",
          "**分母口径**：下表的「可判 run」= 进入本报告统计的 run，"
          "即三角签名表中**同时有同组对与异组对**因而能出判据的 run。"
          "主结果与 S1–S4 使用**完全相同**的可判定义，差别只在纳入哪些 run。", "",
          "**未产出（lineage=none）的去留**：不进入三角签名表，因而**既不进主结果也不进 S4**；"
          "它们的数量见 `lineage.tsv`，不计入下表分母。", "",
          "| lineage | 可判 run | 占比 | 主判据命中 | 命中率 | 说明 |", "|---|---|---|---|---|---|"]
    _desc = {'v3': '本流程按冻结参数重新产出，provenance 完整',
             'legacy_v1_verified': 'v1 产物，经附录 A 判据初筛 + 60 样本零误纳验证后放行；'
                                   '缺 run_platform_sha256 / aligner_version / cap_spec / source_url 等字段',
             'unknown': '血统表中查无记录', 'none': '尚未产出比对结果'}
    for k in sorted(lin):
        h = linhit.get(k, 0)
        L.append(f"| {k} | {lin[k]} | {100.0*lin[k]/tl if tl else 0:.1f}% | {h} | "
                 f"{100.0*h/lin[k] if lin[k] else 0:.2f}% | {_desc.get(k,'—')} |")
    L += ["", f"> 合计 {tl} 个可判 run。两类**不得混算**；S4 为仅用 `lineage=v3` 的并列重算。", ""]
    b, main_res = block("主结果（预注册母文件标准：run/组 ≥2）", per); L += b + [""]

    # S1：仅用 run/组 ≥3 的项目
    #   而预注册 §5 的 S1 是「仅用 **run/组 ≥3** 的项目」—— 平均达标不等于每组都达标，
    #   一个含 2-run 分组的项目会因平均值被拉高而误纳。改为**按最小组**判定。
    #   而不是 triangle 表里的**可判** run。预注册母文件第17行规定的是"登记个体的 run 数"，
    #   第44行才把估计量的分母定义为"可判 run" —— 两者不是一回事。
    #   用可判 run 统计会把 PRJNA1203203（清单最小组 3、可判最小组 2）与
    #   PRJNA1478002（同样 3 vs 2）误排除，共 494 个可判 run、0 命中，使 S1 分母虚低。
    # S1 的筛选基准是**原抽样清单**里登记的组内 run 数（预注册母文件第 17 行），
    # 不是估计量分母所用的"可判 run"（第 44 行）。两者不同：用可判 run 会把
    # PRJNA1203203 / PRJNA1478002（清单最小组 3、可判最小组 2）误排除。
    _mf = collections.defaultdict(collections.Counter)
    _fallback = []          # 记录所有走了回退的项目，供报告标注
    _mf_err = None
    try:
        _tmp = collections.defaultdict(collections.Counter)
        for _r in csv.DictReader(open(manifest, encoding='utf-8'), delimiter='\t'):
            _tmp[_r['bioproject']][_r['group']] += 1
        _mf = _tmp          # 🔴 读满才整体赋值：中途异常不得留下**部分**计数，
    except Exception as _e:
        _mf_err = str(_e)
        print(f"  ⚠ 抽样清单不可读（{_e}）—— S1 全部项目退回按可判 run 统计", file=sys.stderr)
    def min_rpg(a):
        n = _mf.get(a)
        if n: return min(n.values())
        # 清单里查不到该项目：退回按可判 run 统计，**不静默当成 0**（那会把它无声排除出 S1）。
        # 回退必须留痕 —— 它意味着该项目的 S1 判定依据与其它项目**不同口径**。
        m = collections.Counter(r['own_group'] for r in rows if r['bioproject'] == a)
        if m:
            _fallback.append(a)
            print(f"  ⚠ S1：{a} 不在抽样清单中，退回按可判 run 统计", file=sys.stderr)
            return min(m.values())
        return None
    s1 = {a: v for a, v in per.items() if (min_rpg(a) or 0) >= 3}
    drop1 = sorted(set(per) - set(s1))
    if _mf_err or _fallback:
        _n = "> ⚠ **S1 口径警示**："
        if _mf_err: _n += f"抽样清单不可读（{_mf_err}），**全部项目**退回按可判 run 统计；"
        if _fallback: _n += f"以下项目不在抽样清单中、退回按可判 run 统计：{', '.join(sorted(set(_fallback)))}；"
        _n += "该口径与预注册母文件第 17 行不同，读者据此判断 S1 的可比性。"
        L += ["", _n, ""]
    b, r1 = block("S1：仅用 run/组 ≥3 的项目",
                  s1, f"剔除 {len(drop1)} 个项目：{', '.join(drop1) if drop1 else '无'}"); L += b + [""]

    # S2：按物种去重，每物种取 n_group_kept 最多的项目
    best = {}
    for a in per:
        s = sp.get(a, f"UNKNOWN_{a}")
        try: ng = int(smp.get(a, {}).get('n_group_kept', 0))
        except Exception: ng = 0
        if s not in best or ng > best[s][1]: best[s] = (a, ng)
    keep2 = {a for a, _ in best.values()}
    s2 = {a: v for a, v in per.items() if a in keep2}
    drop2 = sorted(set(per) - keep2)
    b, r2 = block("S2：按物种去重（每物种取组数最多者）",
                  s2, f"保留 {len(s2)} 个物种代表；剔除 {len(drop2)} 个：{', '.join(drop2) if drop2 else '无'}"); L += b + [""]

    # S3：剔除被封顶的项目（原组数 > 100）
    def capped(a):
        g = smp.get(a, {})
        try: return int(g['n_group_total']) > 100
        except Exception: return False
    s3 = {a: v for a, v in per.items() if not capped(a)}
    drop3 = sorted(a for a in per if capped(a))
    b, r3 = block("S3：剔除被封顶的项目（原组数 >100）",
                  s3, f"剔除 {len(drop3)} 个：{', '.join(drop3) if drop3 else '无'}"); L += b + [""]

    # 复用产物缺 run_platform_sha256 / aligner_version / cap_spec / source_url 等字段，
    # 故必须给出一个"完全不依赖复用产物"的并列结果，供读者判断复用是否影响结论。
    perv3 = collections.defaultdict(lambda: [0, 0, 0])
    for r in rows:
        if r.get('lineage') != 'v3': continue
        a = r['bioproject']; perv3[a][0] += 1
        perv3[a][1] += int(r['main']); perv3[a][2] += int(r['strict'])
    perv3 = dict(perv3)
    nv3 = sum(v[0] for v in perv3.values())
    b, r4 = block("S4：仅用 lineage=v3 的 run 重算（附录 A5）", perv3,
                  f"纳入 {nv3} 个 v3 血统的可判 run（占全部可判 run 的 "
                  f"{100.0*nv3/tl if tl else 0:.1f}%）；已排除 {tl - nv3} 个非 v3 血统的 run")
    L += b + [""]
    # 因此 S4 与主结果的差异**部分反映样本构成差异**，不能全部解释为"模型稳健性"。
    L += ["> **S4 的性质与偏倚方向（必读）**：S4 是**子集重算（subset sensitivity）**，"
          "不是主结果的替代。两类血统并非随机产生——",
          "> `legacy_v1_verified` 的入选条件是「v1 时期该 run 的下载完整到达抽样上限」，"
          "因而**富集了下载顺利、体量适中的 run**；",
          "> `lineage=v3` 则是「本轮流水线已重做完成」的 run，其先后顺序由项目遍历次序与"
          "链路状况决定，**富集了本轮较早被处理或较易下载的 run**。",
          "> ⇒ 二者在项目构成与 run 特征上均不平衡。**S4 与主结果若出现差异，"
          "无法区分它来自复用产物的质量差异还是来自样本构成差异**；",
          "> 报告该差异时必须同时给出上表的分桶构成，读者据此自行判断。", ""]

    # 🔴 2026-09-12 自查：原先直接调 dl() 并把它的返回值当成 block() 的六元组用，
    #   于是表里出现 "0.0135/0.0077"、CI [418%,939%] 这种明显不可能的数。
    #   dl() 返回 (m, lo, hi, I2, Q, df)；block() 才返回 (输出行, (k,n,m,lo,hi,I2))。
    #   改为复用 block()，与主结果/S1–S4 **同一口径**，避免两套算法各写一遍再对不上。
    nb_block, nb_res = block("审计子集：剔除全部边界态 run（分子与分母同步剔除）", per_nb)
    tot_all = sum(v[0] for v in per.values()); hit_all = sum(v[1] for v in per.values())
    L += ["## 边界态（阈值邻域，判读不稳定）", "",
          f"三个判据（own_med~{LO} / best_other~{HI} / cohesion~{COH}）任一落在 ±{BOUNDR} 内，"
          f"或最佳他组的第一二名分数差 < {2*BOUNDR}（换组会使 cohesion 跳变），即标为边界态。", "",
          f"- 可判 run **{tot_all}** 个，其中边界态 **{b_tot}** 个（{100.0*b_tot/tot_all:.1f}%）",
          f"- 原始规则命中 **{hit_all}** 个，其中落在边界的 **{b_hit}** 个", "",
          "**审计子集（同步剔除边界态的分子与分母）**：", ""]
    L += nb_block
    L += ["",
          "> 🔴 **这个子集不能替代总体结论**。它是**条件子集**：剔除边界态等于只保留"
          "判读远离阈值的 run，而「是否靠近阈值」与该 run 的数据量、组内同质性相关，**不是随机缺失**。",
          "> 🔴 **也不能只从分子里减掉边界命中** —— 那会人为压低比率（分母未同步收缩）。"
          "上表的分子与分母**已同步剔除**。",
          "> 主结果与 S1–S4 一律按**原始规则命中**计（含边界态），因为那是预注册的判据定义；"
          "边界标注只用于判断结论的稳健性，不改变主结果的定义。", ""]

    L += ["## 四项敏感性与主结果并列", "",
          "| 分析 | 命中/可判 | 合并率 | 95%CI | I² |", "|---|---|---|---|---|"]
    for name, r in (("主结果", main_res), ("S1", r1), ("S2", r2), ("S3", r3), ("S4", r4)):
        if r: L.append(f"| {name} | {r[0]}/{r[1]} | {r[2]*100:.2f}% | [{r[3]*100:.2f}%, {r[4]*100:.2f}%] | {r[5]:.1f}% |")
        else: L.append(f"| {name} | — | 项目数不足，未做元分析 | — | — |")
    L += ["", "> 预注册 §5：S1–S3 均须与主结果**并列报告，不得只报有利的一侧**。",
          "> 预注册附录 A5：S4 亦为并列展示。若 S4 与主结果方向不一致，"
          "**照实并列报告该不一致本身**，主结果的定义不因 S4 的取值而改变。"]
    if main_res and r4:
        d = abs(main_res[2] - r4[2]) * 100
        L += ["", f"> S4 与主结果的合并率相差 {d:.2f} 个百分点"
                  f"（主结果 {main_res[2]*100:.2f}% vs S4 {r4[2]*100:.2f}%）。"]
    elif r4 is None:
        L += ["", f"> ⚠ **S4 无法计算**：纳入 {nv3} 个 v3 血统的可判 run，"
                  f"覆盖 {len(perv3)} 个项目（<2 个项目则不做元分析）。",
              f"> 记录口径：S4 纳入={nv3}，合并率=不可计算，95%CI=不可计算，I²=不可计算。",
              "> **这本身是必须报告的事实**：说明当前结论对复用产物的依赖程度无法被量化，"
              "不得因 S4 缺失而略过本节。"]
    open(out, 'w', encoding='utf-8').write("\n".join(L) + "\n")
    print("\n".join(L))
    return 0

if __name__ == '__main__':
    if len(sys.argv) != 5:
        print("用法: s6_meta_v2.py <triangle.tsv> <e1_sampling.tsv> <e1_species.tsv> <out.md>"); sys.exit(2)
    sys.exit(main(*sys.argv[1:5]))
