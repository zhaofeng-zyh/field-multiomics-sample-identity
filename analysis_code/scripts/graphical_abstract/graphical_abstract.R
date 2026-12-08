# ═══ 图形摘要重出（基于 47_graphical_abstract v2）═══
#  ① 上标 R^2 → 纯文本（原 2.41pt < 5pt 下限）
#  ② 真 Arial：theme 的 base_family + theme_void + 【设备 family】三处都要设
#  ③ 主标题 size 3.5(9.96pt) → 2.46(7.0pt)
#  ④ 输出改到 56 号目录
# 图形摘要 v2 —— 视觉优先重做。四幕全部真实数据现算，零抄报告数字。
# 幕1 QC盲区(align_summary) 幕2 指纹可见(gtcheck) 幕3 判定翻转(fig4重算) 幕4 设计不足(真实K子集)
suppressMessages({library(ggplot2); library(patchwork); library(grid)})
HERE <- dirname(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)))
ROOT <- file.path(Sys.getenv("DATA_DIR", "."), "project/_analysis/47_graphical_abstract_20260905")
GA_DIR <- dirname(normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))))
HERE <- normalizePath(file.path(GA_DIR, "..", "figs"))   # _fig_common.R 按 HERE 找 figure_inputs.conf，须指向 figs/
source(file.path(HERE, "_fig_common.R"))
GA_DATA <- Sys.getenv("GA_DATA", file.path(ROOT, "data"))
OUTG <- Sys.getenv("GA_OUT", file.path(Sys.getenv("DATA_DIR", "."), "project/_analysis/58_figures_final_20260923/out")); dir.create(OUTG, showWarnings = FALSE, recursive = TRUE)

INK<-"#1C2B34"; MUT<-"#8A979E"; GRY<-"#C3CBCF"; RED<-"#C0432B"; GRN<-"#3F6E3F"; BLU<-"#3E6E8E"; BG<-"#FBFAF7"
HL <- c("BL3","KL9")
FONT <- "Arial"
base <- theme_minimal(base_size = 7, base_family = FONT) + theme(
  panel.grid.minor = element_blank(),
  panel.grid.major = element_line(colour = "#E8E4DC", linewidth = 0.25),
  plot.background  = element_rect(fill = BG, colour = NA),
  panel.background = element_rect(fill = BG, colour = NA),
  axis.title = element_text(colour = MUT, size = 6.2),
  axis.text  = element_text(colour = MUT, size = 5.8),
  plot.title = element_text(colour = INK, face = "bold", size = 6.3, margin = margin(b = 0.5)),
  plot.subtitle = element_text(colour = MUT, size = 6.0, margin = margin(b = 3)),
  plot.margin = margin(6, 9, 4, 7))

meta <- load_meta90(); inc <- meta[meta$included, ]

## ---------------- 幕 1：常规 QC 看不见 ----------------
al <- read.delim(P$align, stringsAsFactors = FALSE); names(al)[1:3] <- c("sample","reads","uniq")
r2m <- bridge_map(); al$sample <- ifelse(al$sample %in% names(r2m), r2m[al$sample], al$sample)
qc <- merge(inc[, c("sample","garden")], al[, c("sample","reads","uniq")], by = "sample")
qc$readsM <- qc$reads/1e6; qc$flag <- qc$sample %in% HL
stopifnot("QC 样本数应为 88 (KL7/KL12 无比对统计)" = nrow(qc) == 88,
          "缺失应恰为 KL7/KL12" = setequal(setdiff(inc$sample, qc$sample), c("KL7","KL12")),
          "应有 2 个标记样本" = sum(qc$flag) == 2)
top <- qc$sample[which.max(qc$uniq)]
cat(sprintf("[GA1] n=%d  最高比对率样本=%s (%.2f%%)  BL3=%.2f%% KL9=%.2f%%\n",
            nrow(qc), top, max(qc$uniq), qc$uniq[qc$sample=="BL3"], qc$uniq[qc$sample=="KL9"]))
fl <- subset(qc, flag); fl$hj <- ifelse(fl$uniq > mean(range(qc$uniq)), 1, 0)
fl$nx <- ifelse(fl$hj == 1, -1, 1) * 0.075 * diff(range(qc$uniq))
p1 <- ggplot(qc, aes(uniq, readsM)) +
  annotate("rect", xmin = min(qc$uniq), xmax = max(qc$uniq), ymin = min(qc$readsM), ymax = max(qc$readsM),
           fill = "#DDE4E7", alpha = .45) +
  geom_point(data = subset(qc, !flag), colour = GRY, size = 1.05, alpha = .95) +
  geom_point(data = fl, colour = RED, size = 1.9) +
  geom_text(data = fl, aes(x = uniq + nx, label = sample, hjust = hj), colour = RED, size = 1.95, fontface = "bold") +
  scale_x_continuous(expand = expansion(mult = c(.10, .12))) +
  labs(title = "Invisible to QC", subtitle = "every flagged library passes",
       x = "Unique mapping rate (%)", y = "Library size (M reads)") + base

## ---------------- 幕 2：指纹看得见 ----------------
gt <- load_gtcheck()
key <- setNames(inc$tree_registered, inc$sample)
gt <- gt[gt$a %in% inc$sample & gt$b %in% inc$sample, ]
gt$same <- key[gt$a] == key[gt$b]
gt$conc <- 1 - gt$disc
gt$hit  <- gt$same & (gt$a %in% HL | gt$b %in% HL)
stopifnot("同树配对不应为空" = sum(gt$same) > 0, "冲突配对不应为空" = sum(gt$hit) > 0)
cat(sprintf("[GA2] 配对=%d 同树=%d 冲突同树=%d 同树一致性中位=%.3f 冲突中位=%.3f\n",
            nrow(gt), sum(gt$same), sum(gt$hit),
            median(gt$conc[gt$same & !gt$hit]), median(gt$conc[gt$hit])))
sm <- subset(gt, same); ymax <- max(table(cut(gt$conc[!gt$same], 46)))
yr <- -0.13 * ymax
p2 <- ggplot() +
  geom_histogram(data = subset(gt, !same), aes(conc), bins = 46, fill = GRY, colour = NA) +
  geom_hline(yintercept = 0, colour = "#E0DBD2", linewidth = .3) +
  geom_point(data = sm, aes(conc, yr, colour = I(ifelse(hit, RED, GRN))), size = 1.5, alpha = .9) +
  annotate("text", x = min(gt$conc), y = yr, label = "same-label pairs", colour = MUT,
           size = 1.9, hjust = 0, vjust = 2.1) +
  annotate("segment", x = median(sm$conc[sm$hit]), xend = median(sm$conc[sm$hit]),
           y = yr * 1.6, yend = ymax * .72, colour = RED, linewidth = .35, linetype = 3) +
  annotate("text", x = median(sm$conc[sm$hit]), y = ymax * .80, colour = RED, size = 2.1,
           fontface = "bold", label = sprintf("%d conflicts", sum(sm$hit))) +
  scale_y_continuous(breaks = Filter(function(z) z >= 0, pretty(c(0, ymax))),
                     expand = expansion(mult = c(.10, .06))) +
  labs(title = "Visible in the genotype", subtitle = "same-label pairs that do not match",
       x = "Genotype concordance", y = "Library pairs") + base

## ---------------- 幕 3：判定翻转 ----------------
h <- read.delim(file.path(GA_DATA, "ga_fig4_hits.tsv"), stringsAsFactors = FALSE)
h <- h[h$set == unique(h$set)[1], ]
h$lab <- factor(c("as\nlabelled", "orphan\nremoved", "identity\ncorrected"),
                levels = c("as\nlabelled", "orphan\nremoved", "identity\ncorrected"))
h$col <- ifelse(h$n05 > 0, GRN, MUT)
stopifnot("应为 3 个标签版本" = nrow(h) == 3, "重算应给出 0/0/39" = identical(h$n05, c(0L, 0L, 39L)))
cat(sprintf("[GA3] n05=%s minFDR=%s\n", paste(h$n05, collapse="/"),
            paste(sprintf("%.4f", h$minFDR), collapse="/")))
p3 <- ggplot(h, aes(lab, minFDR)) +
  annotate("rect", xmin = .4, xmax = 3.6, ymin = .039, ymax = .05, fill = GRN, alpha = .10) +
  geom_hline(yintercept = .05, colour = RED, linetype = 2, linewidth = .4) +
  geom_segment(aes(xend = lab, y = .05, yend = minFDR, colour = I(col)), linewidth = .5) +
  geom_point(aes(colour = I(col)), size = 2.3) +
  geom_text(aes(label = sprintf("%d", n05), colour = I(col)),
            nudge_x = .30, size = 2.5, fontface = "bold") +
  annotate("text", x = 3.55, y = .0503, label = "FDR 0.05", colour = RED,
           size = 1.9, hjust = 1, vjust = -0.7) +
  scale_y_continuous(limits = c(.039, .069)) +
  scale_x_discrete(expand = expansion(add = .55)) +
  labs(title = "The decision flips", subtitle = "candidates at FDR < 0.05",
       x = NULL, y = "Minimum FDR") + base

## ---------------- 幕 4：验证过了也不够 ----------------
fa <- read.delim(file.path(Sys.getenv("DATA_DIR", "."), "project/_analysis/31_design_requirement_sim_20260904/out/figdata_panel_a.tsv"),
                 stringsAsFactors = FALSE)
fa <- fa[fa$panel == "a", ]
stopifnot("面板 a 应有真实子集" = nrow(fa) > 20)
cat(sprintf("[GA4] 子集=%d R2w 中位=%.3f 超 0.70 占比=%.0f%%\n",
            nrow(fa), median(fa$y), 100*mean(fa$y > .70)))
p4 <- ggplot(fa, aes(factor(x), y)) +
  annotate("rect", xmin = .4, xmax = 5.6, ymin = .70, ymax = 1.04, fill = RED, alpha = .07) +
  geom_hline(yintercept = .70, colour = RED, linetype = 2, linewidth = .4) +
  geom_jitter(width = .16, height = 0, colour = BLU, size = 1.05, alpha = .75) +
  stat_summary(fun = median, geom = "line", aes(group = 1), colour = BLU, linewidth = .55) +
  stat_summary(fun = median, geom = "point", colour = BLU, size = 1.7) +
  annotate("text", x = 3.0, y = 1.02, label = "strong confounding", colour = RED, size = 2.1, vjust = 1) +
  scale_y_continuous(limits = c(.18, 1.06)) +
  labs(title = "Yet still not sufficient", subtitle = "garden confounded with genotype",
       x = "Gardens in subset", y = "Variance-weighted R2") + base

## ---------------- 顶栏与结论条 ----------------
rib <- ggplot() + xlim(0, 100) + ylim(0, 10) + theme_void(base_family = FONT) +
  theme(plot.background = element_rect(fill = BG, colour = NA), plot.margin = margin(4, 9, 0, 9)) +
  annotate("segment", x = 7, xend = 93, y = 5, yend = 5, colour = "#D8D2C6", linewidth = .35) +
  annotate("point", x = c(7, 35.7, 64.3, 93), y = 5, size = 2.4, colour = c(GRN, GRN, BLU, RED)) +
  annotate("text", x = c(7, 35.7, 64.3, 93), y = 8.4, colour = INK, size = 2.25, fontface = "bold",
           label = c("6 gardens", "91 leaf RNA-seq", "5,985-site fingerprint", "2 flagged")) +
  annotate("text", x = c(7, 35.7, 64.3, 93), y = 1.8, colour = MUT, size = 1.95,
           label = c("Pu'er, Yunnan", "field-labelled", "genotype from reads", "2.2% of libraries"))

ver <- ggplot() + xlim(0, 100) + ylim(0, 10) + theme_void(base_family = FONT) +
  theme(plot.background = element_rect(fill = BG, colour = NA), plot.margin = margin(0, 9, 5, 9)) +
  annotate("segment", x = 3, xend = 97, y = 9.2, yend = 9.2, colour = "#D8D2C6", linewidth = .35) +
  annotate("text", x = 50, y = 4.4, colour = INK, size = 2.46, fontface = "bold",
           label = "Identity verification is necessary — but not sufficient") +
  annotate("text", x = 50, y = 0.6, colour = MUT, size = 2.3,
           label = "verify identity, then prove the design can answer the question")

G <- rib / (p1 | p2 | p3 | p4) / ver + plot_layout(heights = c(0.9, 4.2, 1.0))
cairo_pdf(file.path(OUTG, "Graphical_Abstract.pdf"), width = 180/25.4, height = 108/25.4, family = FONT)
print(G); invisible(dev.off())
png(file.path(OUTG, "Graphical_Abstract.png"), width = 180, height = 108, units = "mm", res = 600, type = "cairo", family = FONT)
print(G); invisible(dev.off())
sink(file.path(OUTG,"Graphical_Abstract_sessionInfo.txt")); print(sessionInfo()); sink()
cat("[GA] 出图完成\n")
