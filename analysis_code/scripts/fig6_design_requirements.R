#!/usr/bin/env Rscript
# 2026-11-15：面板标号改为大写粗体；其余同源脚本。
# ═══ FIGURE CONTRACT ═══
#  Claim      : 增加园数买不到可分性；混杂是园间均值效应而非园内结构；
#               共享基因型才是移动可分性的轴；样本量买到的是检验力而非可识别性。
#  Panel→Evid : a/b/c/d ← 31_design_requirement_sim_20260904/out/figdata_panel_{a,b,c,d}.tsv（D1 产物，零合成）
#  Archetype  : 四面板 2×2（方法学论证图）
#  反例       : 若增园有效，(a) 中曲线应随 G 上升越过 0.70 虚线；实测不越
#  Export     : Nature 双栏 183 mm × ≤170 mm，矢量 PDF + 600dpi PNG
#  本次只重渲染不重算统计量（与原脚本同源同数据）
# ═══ v4（2026-09-23，终版）相对 09-15 版的修复 ═══
#  ⑥ 补回 c 图 R2w = 0.70 等值线（图注写 "the contour marks R2 = 0.70"，09-15 版漏画）
#  ⑦ d 图例由内部变量名改为可读标签（含义取自 31_design_requirement_sim/scripts/s4_q3_power.R：arm/reps/v_true）
#  ⑧ d 图例字号 4.6 → 5.5 pt（<5 pt 下限）；阈值文字移离数据；b 图例移到空白区不压柱
#  ⑨ "garden(Zuxiang)" 补空格；茶博园统一译 Tea Expo（与图 1–5 一致）
#  ⑩ 分图字母并入标题（"A   Title"），与图 1–5 同式；PNG 改 cairo 设备并显式 Arial
# ═══ 相对原脚本的规范修复 ═══
#  ① 宽 188 → 183 mm（原 7.4 in 超 Nature 上限）        §23
#  ② 补全中英映射：原脚本 panel_d 未过 tr()、EN 表缺 b/d 词条 ⇒ 门禁检出 7 个中文  §6
#  ③ R[w]^2 下标产生 3.11 pt < 5 pt 下限 ⇒ 改纯文本      §22
#  ④ 字体 Nimbus/Noto → 真 Arial                        §21
#  ⑤ 配色 → Okabe-Ito；发散色标中点保持 0.70（有意义的阈值，非数据中位数）§26.3
suppressMessages({library(ggplot2); library(patchwork); library(scales)})
HERE <- dirname(normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))))
source(file.path(HERE, "_fig_common_skill.R"))   # 与本脚本同目录
OUTDIR <- Sys.getenv("FIG6_OUT", file.path(Sys.getenv("DATA_DIR", "."), "project/_analysis/58_figures_final_20260923/out"))
dir.create(OUTDIR, recursive = TRUE, showWarnings = FALSE)
SRC <- Sys.getenv("FIG6_SRC", file.path(Sys.getenv("DATA_DIR", "."), "project/_analysis/31_design_requirement_sim_20260904/out"))
rd <- function(f) read.delim(file.path(SRC, f), check.names = FALSE, fileEncoding = "UTF-8")

## 完整中英映射（原脚本仅 5 条，此处覆盖四个 panel 的全部分组标签）
EN <- c(
  "不含近克隆园"="excluding near-clonal garden", "含近克隆园"="including near-clonal garden",
  "真实K"="observed K", "园池 ZMZ'"="garden-pooled ZMZ'", "园内 blockdiag(R)"="within-garden blockdiag(R)",
  "园内部分"="within-garden component", "园池部分"="garden-pooled component",
  "确定性分解"="deterministic decomposition", "真实"="observed",
  "严格"="strict", "共享克隆"="shared clones",
  "分层族"="stratified family", "误差"="error", "还原真实"="recovering truth",
  "子集"="subset", "零合成"="no synthetic data",
  "邦崴"="Bangwai", "困鹿山"="Kunlushan", "景迈"="Jingmai",
  "祖祥"="Zuxiang", "牛洛河"="Niuluohe", "茶博园"="Tea Expo")
# 🔴 必须逐词替换而非整串查表：实测存在复合标签「含近克隆园(祖祥)」，
# 原脚本的整串精确匹配对它永远不命中 —— 这正是成品图残留中文的根因。
tr <- function(v){
  x <- as.character(v)
  ks <- names(EN)[order(nchar(names(EN)), decreasing = TRUE)]   # 长键优先，避免短键先吃掉子串
  for (k in ks) x <- gsub(k, EN[[k]], x, fixed = TRUE)
  gsub("garden(", "garden (", x, fixed = TRUE)
}
assert_no_cjk <- function(x, tag){
  bad <- unique(grep("[一-鿿]", x, value = TRUE))
  if (length(bad)) stop(sprintf("FATAL %s 仍含中文: %s", tag, paste(bad, collapse=", ")))
}

a <- rd("figdata_panel_a.tsv"); a$grp <- tr(a$group); assert_no_cjk(a$grp, "panel_a")
med <- aggregate(y ~ x + grp, a, median)
pa <- ggplot(a, aes(x, y, colour = grp)) +
  geom_hline(yintercept = .70, linetype = "22", colour = "grey35", linewidth = .3) +
  geom_point(size = .8, shape = 21, stroke = .18, fill = NA,
             position = position_jitter(width = .10, height = 0, seed = 20260915)) +
  geom_line(data = med, aes(x, y, colour = grp), linewidth = .5) +
  annotate("text", x = 6.1, y = .685, label = "separability threshold R2 = 0.70",
           hjust = 1, size = TXT, colour = "grey25") +
  scale_colour_manual(values = PAL[1:2]) + scale_x_continuous(breaks = 2:6) +
  labs(title = "A   Separability by number of gardens",
       x = "Number of gardens, G", y = "Variance-weighted R2 (top 5 PCs)") +
  th() + theme(legend.position = c(.66, .22), legend.title = element_blank(),
               legend.background = element_rect(fill = alpha("white", .85), colour = NA),
               legend.key.height = unit(2.6, "mm"))

b <- rd("figdata_panel_b.tsv"); b$grp <- tr(b$group); assert_no_cjk(b$grp, "panel_b")
b$grp <- factor(b$grp, levels = unique(b$grp))
pb <- ggplot(b, aes(factor(x), y, fill = grp)) +
  geom_col(position = position_dodge(width = .8), width = .72) +
  # 2026-12-08: 原 label_log 的上标指数只有 4.9 pt，改为 1e−4 写法（全 7 pt）
  scale_y_log10(labels = function(x) ifelse(x == 1, "1", sub("e-0*", "e\u2212", sprintf("%.0e", x)))) + scale_fill_manual(values = PAL[1:3]) +
  labs(title = "B   Eigenvalue spectra of kinship components",
       x = "Eigenvalue rank", y = "Eigenvalue (log scale)") +
  th() + theme(legend.title = element_blank(), legend.direction = "vertical",
               legend.position = "bottom", legend.key.height = unit(2.6, "mm"),
               legend.background = element_rect(fill = alpha("white", .85), colour = NA))

cc <- rd("figdata_panel_c.tsv")
pc <- ggplot(cc, aes(factor(x), factor(y), fill = z_R2w_med)) +
  geom_tile(colour = "white", linewidth = .25) +
  geom_contour(aes(x = as.numeric(factor(x)), y = as.numeric(factor(y)), z = z_R2w_med),
               breaks = 0.70, colour = "grey10", linewidth = .45, inherit.aes = FALSE) +
  # §26.3 发散色标用 RdBu 两端（最差色觉 ΔE 22.7、两臂亮度最对称），
  # 中点钉在【有意义的阈值 0.70】而非数据中位数 —— 否则"刚好达标"会被染成不达标色
  # 🔴 guide_colourbar 默认把色带渲染成【位图】（实测 305x3 px，y-ppi 仅 8 → 门禁 RESOLUTION FAIL）
  # raster = FALSE 改用矢量矩形拼色带，全图保持矢量
  scale_fill_gradient2(low = "#2166AC", mid = "#F7F7F7", high = "#B2182B",
                       midpoint = .70, name = "R2w",
                       guide = guide_colourbar(raster = FALSE, barwidth = unit(3, "mm"),
                                               barheight = unit(18, "mm"))) +
  labs(title = "C   Separability with shared genotypes",
       x = "Shared genotypes, S", y = "Gardens per genotype") +
  th() + theme(legend.position = "right")

d <- rd("figdata_panel_d.tsv"); assert_no_cjk(tr(d$group), "panel_d")
## 可读标签：group = <arm>_reps<k>_v<v_true>（s5_figure_data.R:35）；arm: shared=各园种共享克隆, none=S = 0
lab_d <- function(g){ m <- regmatches(g, regexec("^(shared|none)_reps([0-9]+)_v([0-9.]+)$", g))
  stopifnot("panel_d 分组名格式不符" = all(lengths(m) == 4))
  vapply(m, function(z) sprintf("%s, %s obs/tree, v = %s",
    if (z[2] == "shared") "shared clones" else "no shared clones", z[3], z[4]), "") }
d$grp <- lab_d(d$group)
d$grp <- factor(d$grp, levels = unique(d$grp[order(d$group != sub("^none", "", d$group), d$group)]))
stopifnot(length(unique(d$grp)) <= length(PAL))   # 防"颜色向量少值致静默丢层"
pd <- ggplot(d, aes(x, y, colour = grp, group = grp)) +
  geom_hline(yintercept = .80, linetype = "22", colour = "grey35", linewidth = .3) +
  # 🔴 不用 alpha：透明混合会让 cairo_pdf 把整层栅格化为低 ppi 位图（实测 8 ppi，门禁 FAIL）
  # 改为不透明的浅色边界线表达区间，保持全矢量
  # 2026-09-23 独立复核 P1-1：区间原用点线，与"dotted: LRT"冲突 ⇒ 改为数据点上的细误差棒（Wilson 95%）
  geom_errorbar(aes(ymin = y_lo, ymax = y_up, colour = grp), width = 0, linewidth = .25, show.legend = FALSE) +
  geom_line(linewidth = .45) + geom_point(size = .7) +
  geom_line(aes(y = power_lrt), linetype = "dotted", linewidth = .4, show.legend = FALSE) +   # LRT = 点线（与轴标题一致）
  annotate("text", x = max(d$x), y = .835, label = "power = 0.80", hjust = 1, size = TXT, colour = "grey25") +
  scale_y_continuous(limits = c(0, 1)) +
  # panel_d 实测 8 组，正好是 Okabe-Ito 的色盲安全上限（8 类，ΔE=11.13）
  # ⚠️ 已在上限，若将来组数再增必须加第二编码通道（线型/分面），不能再靠颜色
  scale_colour_manual(values = PAL) + scale_fill_manual(values = PAL) +
  labs(title = "D   Power by total number of observations",
       x = "Total observations", y = "Power (solid: Wald; dotted: LRT)") +
  th() + theme(legend.title = element_blank(), legend.position = c(.66, .30),
               legend.key.height = unit(2.4, "mm"), legend.text = element_text(size = 7),
               legend.background = element_rect(fill = alpha("white", .9), colour = NA))

# 🔴 不用 guides="collect"：本图 4 个 panel 的图例【语义各不相同】，
# collect 会把它们全堆到底部互相挤压并截断（实测）。collect 适用于【重复】图例。
fig <- (pa | pb) / (pc | pd)
FW <- W2; FH <- 180; stopifnot(FW <= 170, FH <= 225)
ggsave(file.path(OUTDIR, "Fig6_design_requirements.pdf"), fig, width = mm(FW), height = mm(FH), units = "in", device = cairo_pdf, family = FONT)
ggsave(file.path(OUTDIR, "Fig6_design_requirements.png"), fig, width = mm(FW), height = mm(FH), units = "in", dpi = 600,
       device = function(filename, width, height, ...) grDevices::png(filename, width = width, height = height, units = "in", res = 600, type = "cairo", family = FONT))
writeLines(capture.output(sessionInfo()), file.path(OUTDIR, "Fig6_sessionInfo.txt"))
cat("[panel_d 图例] ", paste(levels(d$grp), collapse = " | "), "\n")
cat(sprintf("[代码统计|可信] panel a=%d b=%d c=%d d=%d 行\n", nrow(a), nrow(b), nrow(cc), nrow(d)))
