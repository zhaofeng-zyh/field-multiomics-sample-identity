#!/usr/bin/env Rscript
# 2026-11-15：面板标号改为大写粗体；其余同源脚本。
# =============================================================================
# Figure 5 v2 (2026-09-04) —— Confirmatory prediction analyses
#   Panel a: E1 leave-one-garden-out, per-module Delta r vs batch-only baseline   [不变]
#   Panel b: E2 within-garden LOTO, per-module Delta r vs garden+batch baseline   [不变]
#   Panel c: tree-identity permutation negative control — **200 permutations**    [重出]
#
# 为什么必须重出而不是只改图注：
#   v1 的 panel c **画的就是 5 个点**，且 "4/5 permutations keep p < 0.05" 是
#   **烤进图像的副标题**（v1 第 132 行），不是图注。只改稿件图注会留下图文矛盾。
#
# 口径变更（2026-09-04，全部落到图内文字）：
#   · 禁用「severed / 斩断树级遗传连接 / 不源自树身份」——园内置换**保留全部园间块结构**，
#     实测置换后 K 与原 K 的 off-diag 相关中位 0.87 ⇒ 只能说**不能区分**（G4 原口径）。
#   · 派生 p 必须与 95%CI 及偏倚方向同时出现，不得单独以 p>0.05 支撑「非遗传」。
#
#
# 输入（全部为独立复算产物，本脚本【重算】每个绘制值并断言，不抄任何报告数字）：
#   W2  : w2_pred_permodule.tsv / w2_pred_gains.tsv          (E1/E2 面板 a,b)
#   PERM: perm200_result.tsv                                  (面板 c 的 200 次零分布)
#   PERM: perm200_dr0_median.tsv                              (面板 c 的观测阈值, C3 落盘)
# BLANK 模式: TEA_FIG5_BLANK=1 抑制全部数据层文字 geom，供 quantify_12n_v2.py 差分量测。
# =============================================================================
# 2026-09-23 v3（终版）：仅改版式与字体——真 Arial、宽 183 mm（原 259 mm 三联横排改为 a|b 上、c 下）、600 dpi；
#   数据、断言、统计与图内文字未改。
suppressMessages({library(ggplot2); library(patchwork)})
FONT <- "Arial"
local({ fm <- system2("fc-match", "Arial", stdout = TRUE)
  if (!any(grepl("Arial", fm, fixed = TRUE))) stop("fontconfig 未解析到真 Arial: ", fm) })
set.seed(20260903)  # 声明性: 本图无随机布局(无 jitter/无 ggrepel), 种子仅为记账

W2   <- file.path(Sys.getenv("DATA_DIR", "."), "project/_analysis/76_host_genetics_full_swap_20261114/mirror/_analysis/24_P4_4.1_4.2_20260902/_recheck")
PERM <- Sys.getenv("TEA_FIG5_PERM",
        file.path(Sys.getenv("DATA_DIR", "."), "project/_analysis/26_permutation_extension_20260903"))
OUT  <- Sys.getenv("TEA_FIG5_OUT",
        file.path(Sys.getenv("DATA_DIR", "."), "project/_analysis/32_MG2_v05_closure_20260904/fig5/out"))
dir.create(OUT, showWarnings = FALSE, recursive = TRUE)
BLANK <- nzchar(Sys.getenv("TEA_FIG5_BLANK", ""))

pm <- read.delim(file.path(W2, "w2_pred_permodule.tsv"), stringsAsFactors = FALSE)
gn <- read.delim(file.path(W2, "w2_pred_gains.tsv"),     stringsAsFactors = FALSE)
pg <- read.delim(file.path(PERM, "perm200_result.tsv"),  stringsAsFactors = FALSE)
d0 <- read.delim(file.path(PERM, "perm200_dr0_median.tsv"),
                 header = FALSE, col.names = c("k", "v"), stringsAsFactors = FALSE)

## ---- 重算: 每模块 Δr + 中位数 + 精确配对 Wilcoxon（两侧）----
mk <- function(ev, base, models) {
  d <- pm[pm$arm == "main28" & pm$eval == ev, ]
  b <- d[d$model == base, c("module", "r_agg_w2")]
  names(b)[2] <- "r_base"
  do.call(rbind, lapply(models, function(m) {
    x <- merge(d[d$model == m, c("module", "r_agg_w2")], b, by = "module")
    stopifnot(nrow(x) == 10)
    data.frame(model = m, module = x$module, dr = x$r_agg_w2 - x$r_base)
  }))
}
wilx <- function(v) wilcox.test(v, exact = TRUE)$p.value
assert_w2 <- function(ev, base, dd) {
  for (m in unique(dd$model)) {
    v   <- dd$dr[dd$model == m]
    ref <- gn[gn$arm == "main28" & gn$eval == ev & gn$model == m & gn$baseline == base, ]
    stopifnot(nrow(ref) == 1)
    stopifnot(abs(median(v) - ref$median_dr) < 1e-9)
    stopifnot(abs(wilx(v)   - ref$p_wilcox)  < 1e-12)
    cat(sprintf("[assert-OK] %s %-10s median_dr=%+.4f (W2 %+.4f)  p=%.6g (W2 %.6g)\n",
                ev, m, median(v), ref$median_dr, wilx(v), ref$p_wilcox))
  }
}
MODELS <- c("gGBLUP", "metagBLUP", "joint_BGLR")
e1 <- mk("E1", "batch_only",   MODELS); assert_w2("E1", "batch_only",   e1)
e2 <- mk("E2", "garden_batch", MODELS); assert_w2("E2", "garden_batch", e2)

## ---- 面板 c 的观测阈值：用零分布**自身**的 dr0（PV 判定 2 的口径修正），
##      并断言它与 W2 主分析口径在跨实现容差内一致（两条路径给同一个 k）----
OBS_NULL <- as.numeric(d0$v[d0$k == "median_dr0"])
OBS_W2   <- median(e2$dr[e2$model == "gGBLUP"])
stopifnot(is.finite(OBS_NULL), abs(OBS_NULL - OBS_W2) < 1e-6)
OBS_P <- gn$p_wilcox[gn$arm == "main28" & gn$eval == "E2" &
                     gn$model == "gGBLUP" & gn$baseline == "garden_batch"]
NP     <- nrow(pg)
K_SIG  <- sum(pg$p < 0.05)
K_EXC  <- sum(pg$median_dr >= OBS_NULL)
K_POS  <- sum(pg$median_dr > 0)
PDER   <- (K_EXC + 1) / (NP + 1)
CIE    <- binom.test(K_EXC, NP)$conf.int[1:2]
SRKMIN <- 2 / 2^10                      # n=10 双侧精确符号秩的最小可能 p
stopifnot(NP == 200, isTRUE(all.equal(OBS_P, SRKMIN)))
cat(sprintf(paste0("[assert-OK] permutation control (200): obs(null-arm)=%+.15g  obs(W2)=%+.15g\n",
                   "            %d/%d keep p<0.05 | %d/%d reach obs | %d/%d median dr>0\n",
                   "            derived p=(%d+1)/(%d+1)=%.6f  exact 95%%CI=[%.4f, %.4f]\n",
                   "            observed Wilcoxon p=%.9g == signed-rank floor 2/2^10=%.9g\n"),
            OBS_NULL, OBS_W2, K_SIG, NP, K_EXC, NP, K_POS, NP,
            K_EXC, NP, PDER, CIE[1], CIE[2], OBS_P, SRKMIN))

## ---- 主题与配色（与 Fig.1–4 的 _fig_common.R 同源, 摘录以免拉起其七输入体检）----
COL_HL <- "#B2182B"; COL_ACC <- "#2166AC"; COL_MUTED <- "grey35"
PAL_MOD <- c(gGBLUP = "#2166AC", metagBLUP = "#1B7837", joint_BGLR = "#762A83")
LAB_MOD <- c(gGBLUP = "gGBLUP\n(host kinship)", metagBLUP = "metagBLUP\n(microbiome)",
             joint_BGLR = "joint BGLR\n(both kernels)")
TXT <- 7 / ggplot2::.pt
theme_pub <- function(base_size = 7) {   # v3: 正文字号 5–7 pt
  theme_classic(base_size = base_size, base_family = FONT) +
    theme(plot.title    = element_text(face = "bold", size = base_size, hjust = 0,
                                       margin = margin(b = 2)),
          plot.subtitle = element_text(size = base_size, colour = COL_MUTED,
                                       margin = margin(b = 4), lineheight = 1.1),
          axis.title = element_text(size = base_size),
          axis.text  = element_text(size = base_size, colour = "grey20"),
          plot.margin = margin(5, 6, 4, 5))
}
ptxt <- function(p) ifelse(p < 0.001, sprintf("p = %.2g", p), sprintf("p = %.3f", p))

## 面板 a/b 共用构图: 每模块一点(确定性水平散开), 中位横杠, 顶部 Wilcoxon p  [与 v1 同]
gain_panel <- function(dd, ttl, sub, ylim_) {
  dd$model <- factor(dd$model, levels = MODELS)
  dd$x <- as.numeric(dd$model) + ((dd$module - 5.5) / 5.5) * 0.28  # 确定性偏移, 无 jitter
  med <- aggregate(dr ~ model, dd, median)
  pv  <- sapply(MODELS, function(m) wilx(dd$dr[dd$model == m]))
  ymax <- ylim_[2] - 0.02
  g <- ggplot(dd, aes(x = x, y = dr, colour = model)) +
    geom_hline(yintercept = 0, linewidth = 0.35, colour = "grey60", linetype = "22") +
    geom_point(size = 1.1, alpha = 0.75, stroke = 0) +
    geom_segment(data = med, aes(x = as.numeric(model) - 0.32, xend = as.numeric(model) + 0.32,
                                 y = dr, yend = dr, colour = model),
                 linewidth = 0.9, inherit.aes = FALSE) +
    scale_colour_manual(values = PAL_MOD, guide = "none") +
    scale_x_continuous(breaks = seq_along(MODELS), labels = LAB_MOD[MODELS],
                       limits = c(0.5, length(MODELS) + 0.5)) +
    coord_cartesian(ylim = ylim_, clip = "off") +
    labs(title = ttl, subtitle = sub,
         x = NULL, y = expression(Delta * italic(r) ~ "vs baseline (per metabolite module)")) +
    theme_pub()
  if (!BLANK)
    g <- g + annotate("text", x = seq_along(MODELS), y = ymax,
                      label = ptxt(pv), size = 2.5, colour = "grey20", vjust = 1)
  g
}
pa <- gain_panel(e1,
  "A   E1 cross-garden transfer (LOGO)",
  "Kernel models against the batch-only baseline (28 trees, 10 modules;\nbaseline r defined in 2/6 folds; common-fold gains closer to zero).",
  c(-0.78, 1.36))
pb <- gain_panel(e2,
  "B   E2 within-garden (LOTO)",
  "Nominal exceedance over garden+batch (gGBLUP, joint BGLR);\nthe main metric carries a LOO baseline artefact; see panel C.",
  c(-0.78, 1.36))

## ---- 面板 c: 200 次置换的零分布（重出；v1 是 5 个棒棒糖点）----
BW  <- 0.025
pc_df <- data.frame(median_dr = pg$median_dr,
                    cls = ifelse(pg$median_dr >= OBS_NULL, "at_or_above", "below"))
hmax <- max(table(cut(pc_df$median_dr,
                      breaks = seq(floor(min(pc_df$median_dr)/BW)*BW,
                                   ceiling(max(pc_df$median_dr)/BW)*BW + BW, by = BW))))
YTOP <- hmax * 1.55
pc <- ggplot(pc_df, aes(x = median_dr, fill = cls)) +
  geom_histogram(binwidth = BW, colour = "white", linewidth = 0.18, boundary = 0) +
  geom_vline(xintercept = 0, linewidth = 0.35, colour = "grey60", linetype = "22") +
  geom_vline(xintercept = OBS_NULL, linewidth = 0.6, colour = COL_HL) +
  scale_fill_manual(values = c(at_or_above = COL_ACC, below = "grey72"), guide = "none") +
  # 用 coord_cartesian 做视窗裁剪、不在 scale 上设 limits：后者会把范围外的数据置 NA
  # 并静默丢弃（本图数据全在窗内，实测 sum(count)=200 未丢，但保留会产生无法解释的
  # "Removed N rows" 告警；§12h-3 要求日志里的每一行都能被解释）。
  scale_x_continuous(breaks = seq(0, 0.6, 0.2)) +
  coord_cartesian(xlim = c(-0.06, 0.72), ylim = c(0, YTOP), clip = "off") +
  labs(title = "C   Identity-permutation control (n = 200)",
       subtitle = paste0("Genotype columns permuted within gardens with garden\n",
                         "blocks kept; the null is therefore conservative."),
       x = expression("median" ~ Delta * italic(r) ~ "vs garden+batch, per permutation"),
       y = "permutations") +
  theme_pub()   # v3: c 独占下行，不再需要左侧档距
if (!BLANK)
  pc <- pc +
    annotate("text", x = OBS_NULL + 0.018, y = YTOP, hjust = 0, vjust = 1, size = TXT,
             colour = COL_HL, lineheight = 1.05,
             label = sprintf("observed\n%+.3f", OBS_NULL)) +
    annotate("text", x = 0.015, y = YTOP, hjust = 0, vjust = 1, size = TXT,   # v3: 移到 x=0 虚线右侧，避免虚线穿字
             colour = "grey20", lineheight = 1.15,
             label = sprintf(paste0("%d/%d keep p < 0.05\n%d/%d have median Δr > 0\n",
                                    "%d/%d reach the observed value\n",
                                    "derived p = %.3f (95%% CI %.3f–%.3f)"),
                             K_SIG, NP, K_POS, NP, K_EXC, NP, PDER, CIE[1], CIE[2]))

fig <- (pa | pb) / pc + plot_layout(heights = c(1, 0.78))
stem <- if (BLANK) "BLANK_Fig5_confirmatory_prediction" else "Fig5_confirmatory_prediction"
FW <- 170/25.4; FH <- 160/25.4
stopifnot(FW * 25.4 <= 170 + 1e-6, FH * 25.4 <= 225 + 1e-6)
ggsave(file.path(OUT, paste0(stem, ".pdf")), fig, width = FW, height = FH, device = cairo_pdf, family = FONT)
ggsave(file.path(OUT, paste0(stem, ".png")), fig, width = FW, height = FH, dpi = 600, device = function(filename, width, height, ...) grDevices::png(filename, width = width, height = height, units = "in", res = 600, type = "cairo", family = FONT))
bb <- ggplot_build(pc)$data[[1]]
stopifnot(sum(bb$count, na.rm = TRUE) == NP)   # 断言 200 次全部进入直方图，无静默丢弃
cat(sprintf("[assert-OK] panel c histogram retains all %d permutations (sum of bin counts)\n",
            sum(bb$count, na.rm = TRUE)))
cat(sprintf("[saved] %s/%s.{pdf,png}  (183x150 mm @600dpi)\n", OUT, stem))
## 数值层落盘：图上每个统计量都可被 receipt 复算（§12o「receipt 写可复算断言」）
if (!BLANK)
  writeLines(c(sprintf("obs_null_arm\t%.17g", OBS_NULL), sprintf("obs_w2_arm\t%.17g", OBS_W2),
               sprintf("n_perm\t%d", NP), sprintf("k_sig\t%d", K_SIG),
               sprintf("k_exceed\t%d", K_EXC), sprintf("k_positive\t%d", K_POS),
               sprintf("derived_p\t%.17g", PDER),
               sprintf("ci_lo\t%.17g", CIE[1]), sprintf("ci_hi\t%.17g", CIE[2]),
               sprintf("obs_wilcox_p\t%.17g", OBS_P),
               sprintf("signrank_floor\t%.17g", SRKMIN)),
             file.path(OUT, "Fig5c_plotted_values.tsv"))
cat("[代码统计|可信] assertions passed: E1 3 models + E2 3 models + control(obs + ",
    NP, " permutations); all recomputed from primary tables\n", sep = "")
