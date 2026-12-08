# Figure 1–4 输入契约（Input contract for Figures 1–4）

> 本文件回答外部复现者最先撞到的那个问题：**这四个脚本到底要读哪些文件、什么格式、哪些字段、
> 什么单位、行列各代表什么、有哪些必须满足的取值约束。**
>
> 外部复现者拿到本包后**第一个脚本第一次读文件即 `cannot open file`** ——
> 因为原先的 `_fig_common.R` 把 7 个输入写成了原始机器上的绝对路径。
> 现已改为可配置解析，并随包附一份**合成算例**，使代码在没有真实数据时也能端到端跑通。

---

## 一、四个脚本与输入的对应关系

| 稿件项 | 脚本 | 依赖 | 直接读取的输入 |
|---|---|---|---|
| Figure 1 | `fig1_discovery_and_qc_blindspot.R` | `_fig_common.R` | `frozen` · `align` · `bridge` · `counts` |
| Figure 2 | `fig2_fingerprint_heatmap.R` | `_fig_common.R` | `frozen` · `gtcheck` · `bridge` |
| Figure 3 | `fig3_sameplant_test.R` | `_fig_common.R` | `gtcheck` · `bridge` · `pa` |
| Figure 4 | `fig4_before_after_correction.R` | `_fig_common.R` | `frozen` · `counts` · `bridge` |

`_fig_common.R` 是**四个脚本共同的依赖**（装载函数、配色、theme、出图落盘）。
它必须与四个脚本同目录；`run_figs_M1.sh` 已按此假设写好。
`fpqc`（`per_sample_QC.csv`）在 `_fig_common.R` 里声明但 **Fig 1–4 均未消费**，
保留是为了让 `P` 列表与指纹流程的完整输入集一致；缺它不影响四张图（可用 `TEA_SKIP_INPUT_CHECK=1` 跳过体检）。

## 二、七个输入的契约

规范文件名用于「输入根目录 + 文件名」模式（`TEA_INPUT_ROOT`）。
所有文本文件均为 **UTF-8**；`frozen` 额外要求 **带 BOM**（脚本用 `fileEncoding="UTF-8-BOM"` 读取）。

| key | 环境变量 | 规范文件名 | 格式 | 行 = | 列 / 字段（脚本实际消费的） | 单位 / 取值约束 |
|---|---|---|---|---|---|---|
| `frozen` | `TEA_FROZEN` | `frozen_map.csv` | CSV（UTF-8 **BOM**，无注释行） | 一个样本×一种组学 | `原始样本ID`（字符，唯一）· `园`（六值：邦崴/困鹿山/景迈/祖祥/牛洛河/茶博园）· `类型`（古树/栽培型）· `组织`（叶/根/…）· `组学`（转录组/…）· `纳排状态`（纳入/排除）· `第一手田间树_20260716`（登记树号）· `修正树号_DNA_20260718`（空=未更正；非空时脚本取 `(` 前的部分） | **硬约束**：`组学=="转录组" & 组织=="叶"` 的行数必须 **= 91**；其中 `纳排状态=="纳入"` 必须 **= 90**；被排除的必须**恰为 `BL12`**。三条断言写在 `_fig_common.R::load_meta90()`，不满足即 `stopifnot` 失败 |
| `gtcheck` | `TEA_GTCHECK` | `gtcheck.txt` | 文本，`bcftools gtcheck` 输出 | 一行一对样本 | 以 `DCv2\t` 开头的行，制表符分隔：`[2]`样本 a · `[3]`样本 b · `[6]` nSitesCompared（整数）· `[7]` nMatch（整数）。其余列不读 | 不一致度由脚本现算：`disc = 1 - nMatch/nSites`，量纲为**基因型不一致比例**（0–1，无单位）。**预注册下限：任一被使用配对的 nSites 必须 > 1000**。Fig2 要求 90 个纳入叶库的**全部两两配对齐全**（距离矩阵不得有 NA）；Fig3 另需 30 个重复采样叶库的全部配对 |
| `fpqc` | `TEA_FPQC` | `per_sample_QC.csv` | CSV（UTF-8） | 一行一样本 | `sample,garden,tissue,tree,frozen_gN,status,call_rate,best_match,best_conc,2nd_match,2nd_conc,margin,new_cluster` | **Fig 1–4 不消费**；`call_rate`/`*_conc`/`margin` 为 0–1 比例 |
| `align` | `TEA_ALIGN` | `align_summary.tsv` | TSV（UTF-8，含表头） | 一行一测序文库 | **按位置读前三列**：第 1 列样本名、第 2 列总 reads、第 3 列唯一比对率（脚本随即改名为 `sample/reads/uniq`） | `reads` 单位 = **条 read**（脚本除以 1e6 后作「million reads」）；`uniq` 单位 = **百分数**（0–100，**不是** 0–1）。样本名允许是厂商交付名（见 `bridge`） |
| `counts` | `TEA_COUNTS` | `counts_all_leaf_and_root.txt` | featureCounts 风格 TSV；**首行以 `#` 开头**（脚本用 `comment.char="#"` 跳过） | 一行一基因 | 前 6 列固定为 `Geneid,Chr,Start,End,Strand,Length`；第 7 列起每列一个文库。列名可为 BAM 路径，脚本取 `basename()` 后去掉 `.sorted.bam` 后缀 | 计数为**非负整数原始 read counts**（未标准化）。**本文件同时含叶与根样本**，脚本按 `frozen` 筛选：Fig1 断言取到的叶库 **恰为 90**；Fig4 断言三个标签版本的样本数 **恰为 91 / 90 / 90**，即 91 个叶库（含 `BL12`）全部要在列里 |
| `bridge` | `TEA_BRIDGE` | `vendor_id_bridge.csv` | CSV（UTF-8） | 一行一个被重编号的样本 | `华大交付名`（厂商交付时的文库名）· `原始采样编号`（采样时的样本编号） | 用于把 `gtcheck` / `counts` / `align` 里出现的厂商交付名映射回采样编号。**只覆盖被重编号的样本**（本研究为景迈的 7 个叶库与 8 个根库），未出现在表中的名字原样保留 |
| `pa` | 冻结的预注册分析结果文件 | 不在本仓库内；校验值见 `FROZEN_FILES_SHA256.tsv`，文件可向通讯作者索取 | 无（非测序数据） | 需索取 |

## 三、路径解析优先级（`_fig_common.R`）

1. **逐项环境变量**：`TEA_FROZEN` / `TEA_GTCHECK` / `TEA_FPQC` / `TEA_ALIGN` / `TEA_COUNTS` / `TEA_BRIDGE` / `TEA_PA`
2. **同目录 `figure_inputs.conf`** 的 `key = path` 行（模板见 `figure_inputs.conf.example`）
3. **输入根目录**：`TEA_INPUT_ROOT`（或 conf 里的 `input_root`）+ 上表「规范文件名」
4. **内置默认**：包内 `example_data_SYNTHETIC/`（**合成算例**）

输出目录：`TEA_FIG_OUT` > conf 的 `out` > 默认 `<code>/figs_out`（合成模式下为 `<code>/figs_out_SYNTHETIC`）。

任一输入缺失时，`_fig_common.R` 会**一次性列出全部缺失项**并给出以上四种提供方式，
而不是等到第一次 `read.*` 才抛 `cannot open file`。

## 四、真实输入数据的归属与获取（Data provenance）

| key | 数据归属 | 载体 / 仓储 | 登录号 | 释放条件 / embargo |
|---|---|---|---|---|
| `counts` | 本研究产生的叶（及根）转录组 read counts，由原始 fastq 比对 *Camellia sinensis* cv. Zijuan 参考基因组后 featureCounts 汇总 | 原始测序数据拟提交 **GSA @ NGDC**；counts 矩阵作为 processed data 随同提交 | 见仓库 README「Data availability」 | 与稿件同步释放；见仓库 README |
| `gtcheck` | 由上述转录组数据经 RNA-SNP 指纹流程（`scripts/fp/`）产出的逐对基因型一致性表 | 随 GSA 提交的 processed data；流程工具 `rnafp` 单独成库（MIT + CITATION.cff + 可运行合成算例） | 见仓库 README | 同上 |
| `align` | 比对率与深度汇总，同一批转录组数据的 QC 产物 | 同上 | 见仓库 README | 同上 |
| `frozen` | 采样与身份的冻结映射表（样本 ↔ 园 ↔ 登记树 ↔ 纳排），本研究元数据 | 随稿以 Supplementary Table 形式提交，并随 GSA 的 BioSample 元数据一并释放 | 见仓库 README | 同上 |
| `bridge` | 厂商交付名 ↔ 采样编号 的桥接表，本研究元数据 | 同 `frozen` | 见仓库 README | 同上 |
| `pa` | 冻结的预注册分析结果文件 | 不在本仓库内；校验值见 `FROZEN_FILES_SHA256.tsv`，文件可向通讯作者索取 | 无（非测序数据） | 需索取 |
| `fpqc` | 指纹流程逐样本 QC | 同 `gtcheck` | 见仓库 README | 同上 |
| 参考基因组 | 第三方公开数据 | NGDC GWH | **GWHBQCB** | 已公开 |
| 公开复现数据集 | 第三方公开数据 | NCBI BioProject | **PRJNA562973** | 已公开 |

> **现状如实声明**：截至本文件写成时，本研究数据**尚未提交**、登录号**尚未分配**，
> 故**本仓库自身无法复现 Figure 1–4 的真实图**。这一点已同步写入稿件
> Code accessibility 与 `README_code_deposit.md`，不以「代码已提供」掩盖。
> 真实图的完整复现，须等数据按上表释放后进行。

## 五、合成算例（`example_data_SYNTHETIC/`）—— 它是什么、不是什么

**是什么**：由 `make_synthetic_example.R`（固定随机种子 `20260902`）生成的一套结构合规的假数据，
让四个脚本在**没有真实数据**时也能端到端跑通、并输出可核验的示例结果。
它复制的只是**稿件已公开的设计结构**（样本编号、六园、3 库/树的重复采样、孤儿库 `BL12`、
两个被更正的库 `BL3`/`KL9`），因此第二节的全部硬约束都能被真实地检验到 ——
**跑通合成算例 ≡ 输入契约被正确实现**。

**不是什么**：它**不是**实测数据，**不是**论文的图，**不能**用于任何科学结论
目录内有 `.SYNTHETIC_EXAMPLE` 标记文件、有 `MANIFEST_SYNTHETIC.md`（逐文件 sha256），
`_fig_common.R` 检测到标记后会在 stdout 打印醒目双语提示、把输出写进 `figs_out_SYNTHETIC/`，
并在该目录留下 `_SYNTHETIC_OUTPUT_请勿用于任何科学结论.txt`。

**跑法**：

```bash
cd code/scripts/figs
Rscript make_synthetic_example.R        # 生成 ../../example_data_SYNTHETIC/
bash   run_figs_SYNTHETIC_example.sh    # 端到端出四张图（Fig3 的园内穷举置换约需 15–30 s x2）
```

**注意有两个 `pa_result.json`，不可混淆**：`example_data_SYNTHETIC/pa_result.json` 是合成占位
（置换 p 为 null）；真实冻结输出不在本仓库内（校验值见 `FROZEN_FILES_SHA256.tsv`）。
七个输入中它是唯一随包提供真实版本的——设 `TEA_PA` 指向它即可让 Fig3 的交叉核对
使用真实冻结结果；其余六个输入仍需按上表获取。
**混合输入时输出一律标合成**：只要任一输入所在目录带 `.SYNTHETIC_EXAMPLE` 标记，
`_fig_common.R` 即进入合成模式（2026-09-02 W-6 修复，fail-safe 方向）。

**用真实数据跑**（数据释放后）：把七个路径写进 `figure_inputs.conf`（从 `figure_inputs.conf.example` 复制），
或逐项设环境变量，然后 `bash run_figs_M1.sh`。

## 六、能力边界（不以沉默掩盖）

- 合成算例**只验证代码可运行与契约可满足**，不验证任何科学结论；其图与真实图不可比。
- 合成的不一致度分布是按「同株低 / 同园异株高 / 跨园更高」人为构造的，
  因此 Fig2/Fig3 在合成数据上的判定分布与真实数据不同（这是设计使然，不是缺陷）。
- 合成的 `pa_result.json` **不含**穷举置换 p 值（写为 `null`），
  故 Fig3 的「与冻结 pa_result.json 交叉核对」那一行会打印 `NA` —— 这是有意为之，
  避免用编造的数字冒充冻结结果。
- 图件 PNG 的**逐字节**可复现性依赖渲染环境（R 与包版本、**以及主机字体集合**）。
  2026-09-02 实测：本机字体集合于 2026-08-31 变更后，Fig1/3/4 的 PNG 哈希已不能复现
  2026-08-29 的登记值，而**四个脚本打印的全部数值逐字复现**。
  详见 `README_code_deposit.md` 第十节。
