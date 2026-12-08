#!/usr/bin/env Rscript
# 2026-11-15：面板标号改为大写粗体；其余同源脚本。
# =============================================================================
# Fig. 4  What correcting two library-to-tree assignments does downstream
#   a  The aggregation the test rests on, and what the correction changes
#   b  Candidates at FDR < 0.05 under three label versions x three gene-set conventions
#   c  Genome-wide logFC, original vs corrected: r is high, the slope is not 1
#   d  Ranked FDR: the ordering barely moves, the threshold decision flips
#   e  Regression slopes with 95% CI -- which step changes the effect scale
# 全部从原始 counts 现算 (不读任何既有 rds/报告数字)
# 措辞上限: FDR 命中一律称 exploratory candidates, 禁称 DEG / significant
# --- v0.5 订正 (2026-08-29, E2 目视检查 F-A2) ---
#   面板 d 的「FDR = 0.10」原被浅蓝曲线横穿, 已左移到 x=6 的空白区并加不透明白底;
#   「FDR = 0.05」位置不变, 一并加白底。详见下方 pD 处注释。
# =============================================================================
suppressMessages({library(ggplot2); library(patchwork); library(edgeR); library(limma)})
HERE <- dirname(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)))
source(file.path(HERE, "_fig_common.R"))
## --- 渲染确定性 (2026-08-29, 任务 figseed): 顶部固定 ambient RNG。
##     ggrepel 的 seed 缺省值为 NA, 届时它会用 sample.int() 从 ambient RNG 抽一个种子
##     (ggrepel 0.9.8 makeContent.textrepeltree 第 27-28 行), 故 ambient 不固定则出图不确定。
set.seed(20260829)

ANCIENT <- c("Bangwai", "Kunlushan", "Jingmai")
meta <- load_meta90()
## 2026-11-14 完整互换版：在原有两处更正(BL3、KL9)之外，把 KL7 改到 KL9 的登记树（回访 DNA 支持 KL7 与 KL9 互换）
stopifnot(meta$tree_registered[meta$sample == "KL7"] == "K-田间树2", meta$tree_revised[meta$sample == "KL9"] == "K-田间树2",
          meta$tree_revised[meta$sample == "KL7"] == "K-田间树2", meta$tree_revised[meta$sample == "BL3"] == "B-田间树2")
meta$tree_revised[meta$sample == "KL7"] <- meta$tree_registered[meta$sample == "KL9"]
stopifnot(all(table(meta$tree_revised[meta$included & grepl("^K-", meta$tree_revised)]) == 3))

## ---------------- counts -> 三个标签版本 ----------------
cnt <- read.delim(P$counts, comment.char = "#", check.names = FALSE)
rownames(cnt) <- cnt$Geneid
mat <- as.matrix(cnt[, -(1:6)])
colnames(mat) <- sub("\\.sorted\\.bam$", "", basename(colnames(mat)))
r2m <- bridge_map()
colnames(mat) <- ifelse(colnames(mat) %in% names(r2m), r2m[colnames(mat)], colnames(mat))
cat(sprintf("[Fig4] counts matrix: %d genes x %d libraries (leaf + root; must be filtered)\n",
            nrow(mat), ncol(mat)))

V <- list(
  `91 original labels`        = data.frame(sample = meta$sample,
                                           tree = meta$tree_registered,
                                           garden = as.character(meta$garden)),
  `90, orphan removed`        = data.frame(sample = meta$sample[meta$included],
                                           tree = meta$tree_registered[meta$included],
                                           garden = as.character(meta$garden[meta$included])),
  `90, orphan removed +\n3 assignments corrected` =
                                data.frame(sample = meta$sample[meta$included],
                                           tree = meta$tree_revised[meta$included],
                                           garden = as.character(meta$garden[meta$included])))
for (nm in names(V)) V[[nm]] <- V[[nm]][V[[nm]]$sample %in% colnames(mat), ]
stopifnot("三版样本数应为 91 / 90 / 90" = identical(unname(sapply(V, nrow)), c(91L, 90L, 90L)))
cat(sprintf("[Fig4] label versions: %s\n",
            paste(sprintf("%s = %d libraries, %d trees", gsub("\n", " ", names(V)),
                          sapply(V, nrow), sapply(V, function(d) length(unique(d$tree)))),
                  collapse = " | ")))

tree_counts <- function(L) {
  trees <- unique(L$tree)
  tc <- sapply(trees, function(t) rowSums(mat[, L$sample[L$tree == t], drop = FALSE]))
  colnames(tc) <- trees
  # 断言: 一棵观测树只能属于一个园
  stopifnot("同一棵树被指派到多个园" =
    all(tapply(L$garden, L$tree, function(x) length(unique(x))) == 1))
  list(tc = tc, garden = L$garden[match(trees, L$tree)])
}
keepset <- function(L) { X <- tree_counts(L)
  rownames(X$tc)[suppressWarnings(filterByExpr(DGEList(counts = X$tc)))] }
test_on <- function(L, genes) {
  X  <- tree_counts(L)
  y  <- suppressMessages(normLibSizes(DGEList(counts = X$tc[genes, , drop = FALSE])))
  lc <- cpm(y, log = TRUE, prior.count = 2)
  gd <- unique(X$garden)
  gm <- sapply(gd, function(g) rowMeans(lc[, X$garden == g, drop = FALSE])); colnames(gm) <- gd
  ty <- factor(ifelse(gd %in% ANCIENT, "Ancient", "Cultivated"), levels = c("Cultivated", "Ancient"))
  topTable(eBayes(lmFit(gm, model.matrix(~ ty))), coef = 2, number = Inf, sort.by = "none")
}
ks <- lapply(V, keepset)
cat(sprintf("[Fig4] filterByExpr gene sets: %s ; intersection = %d\n",
            paste(sapply(ks, length), collapse = " / "), length(Reduce(intersect, ks))))
SETS <- list(`Intersection of\nthe three sets` = Reduce(intersect, ks),
             `Gene set of the\ncorrected version` = ks[[3]],
             `Gene set of the\noriginal version` = ks[[1]])
RES <- lapply(SETS, function(gs) lapply(V, test_on, genes = gs))

hits <- do.call(rbind, lapply(names(RES), function(sn) do.call(rbind, lapply(names(RES[[sn]]), function(vn)
  data.frame(set = sn, version = vn, n_genes = length(SETS[[sn]]),
             n05 = sum(RES[[sn]][[vn]]$adj.P.Val < 0.05),
             n10 = sum(RES[[sn]][[vn]]$adj.P.Val < 0.10),
             minFDR = min(RES[[sn]][[vn]]$adj.P.Val), stringsAsFactors = FALSE)))))
hits$version <- factor(hits$version, levels = names(V))
hits$set     <- factor(hits$set, levels = names(SETS))
cat("[Fig4b] candidates at FDR < 0.05 (recomputed from raw counts):\n")
print(transform(hits, version = gsub("\n", " ", version), set = gsub("\n", " ", set)), row.names = FALSE)

## ---------------- a: 聚合示意 ----------------
lx  <- c(2.10, 2.98, 3.86, 4.74, 5.62, 6.50)
lib <- data.frame(x = lx, y = 3, lab = c("BL1", "BL2", "BL3", "BL4", "BL5", "BL6"))
tre <- data.frame(x = c(2.54, 5.62), y = 2, lab = c("Tree B1", "Tree B2"))
ed  <- data.frame(x = lx[c(1, 2, 4, 5, 6)], xend = c(2.54, 2.54, 5.62, 5.62, 5.62))
pA <- ggplot() +
  geom_segment(data = ed, aes(x = x, y = 2.76, xend = xend, yend = 2.24),
               colour = "grey65", linewidth = 0.4) +
  annotate("segment", x = lx[3], xend = 2.54, y = 2.76, yend = 2.24,
           colour = "grey78", linewidth = 0.4, linetype = 3) +
  annotate("segment", x = lx[3], xend = 5.62, y = 2.76, yend = 2.24,
           colour = COL_HL, linewidth = 0.7) +
  geom_segment(data = tre, aes(x = x, y = 1.76, xend = 4.08, yend = 1.26),
               colour = "grey65", linewidth = 0.4) +
  # 2026-12-08 GigaScience 7 pt：圆点装不下 7 pt 文库名，改为与"field tree"同式的圆角外观矩形
  geom_tile(data = lib, aes(x, y), width = 0.74, height = 0.30, fill = "#DCE6EF",
            colour = "grey45", linewidth = 0.25) +
  geom_tile(data = subset(lib, lab == "BL3"), aes(x, y), width = 0.74, height = 0.30,
            fill = "#F6D3D3", colour = COL_HL, linewidth = 0.5) +
  geom_text(data = lib, aes(x, y, label = lab), size = TXT, colour = "grey15") +
  ## 版面修复 (2026-08-29, §12n): 原 shape=22 正方形边长 67 px, 而 "Tree B1" 字形宽 83-84 px,
  ##   左右合计溢出 16-17 px (1.35-1.44 mm), 框描边直穿字形 => §12n「视觉穿透」直接 FAIL。
  ##   改为等高加宽的矩形: width 1.1667 x-unit = 100 px (左右各留白 8 px), height 0.2945 y-unit = 67 px
  ##   (标定: 85.71 px/x-unit, 227.50 px/y-unit @300dpi)。linewidth 0.232 使 lwd 与原 stroke=0.35 等效。
  ##   仅改几何尺寸: 坐标、配色、图层顺序、数据与统计全部不变。
  geom_tile(data = tre, aes(x, y), width = 1.30, height = 0.30, fill = "#DDEBD6",
            colour = "#3F6E3F", linewidth = 0.232) +
  geom_text(data = tre, aes(x, y, label = lab), size = TXT, colour = "grey15") +
  annotate("point", x = 4.08, y = 1.10, shape = 23, size = 11.5, fill = "#EFE6F2",
           colour = "#762A83", stroke = 0.35) +
  annotate("text", x = 4.08, y = 1.10, label = "mean", size = TXT, colour = "grey15") +
  annotate("text", x = -1.75, y = 3, label = "libraries", size = TXT, colour = COL_MUTED, hjust = 0) +
  annotate("text", x = -1.75, y = 2, label = "field trees\n(raw counts\nsummed)", size = TXT,
           colour = COL_MUTED, hjust = 0, lineheight = 0.95) +
  annotate("text", x = -1.75, y = 1.10, label = "gardens\n(equally\nweighted)", size = TXT,
           colour = COL_MUTED, hjust = 0, lineheight = 0.95) +
  scale_x_continuous(limits = c(-1.80, 7.10)) + scale_y_continuous(limits = c(0.62, 3.42)) +
  labs(title = "A   Aggregation from libraries to gardens",
       subtitle = "one unchanged pipeline, three label versions; only the\nlibrary-to-tree edges differ. Dotted: registered edge; red:\nBL3 moved to tree B2 (KL7/KL9 exchange not drawn)") +
  theme_void(base_size = 7, base_family = FONT) +
  theme(plot.title = element_text(face = "bold", size = 7, hjust = 0, margin = margin(b = 1)),
        plot.subtitle = element_text(size = 7, colour = COL_MUTED, margin = margin(b = 3), lineheight = 1.1),
        plot.margin = margin(5, 4, 4, 5))

## ---------------- b: 命中数 ----------------
pB <- ggplot(hits, aes(set, n05, fill = version)) +
  geom_col(position = position_dodge(width = 0.78), width = 0.70) +
  geom_text(aes(label = n05), position = position_dodge(width = 0.78),
            vjust = -0.45, size = TXT, colour = "grey20") +
  scale_fill_manual(values = c("#9AA5B1", "#7FA8C9", "#B2182B"), name = NULL,
                    labels = c("91 original", "90, orphan removed", "90, + 3 corrected")) +
  scale_y_continuous(limits = c(0, 48), expand = expansion(mult = c(0, 0.02))) +
  labs(x = NULL, y = "Exploratory candidates at FDR < 0.05",
       title = "B   Candidate counts under three gene-set conventions",
       subtitle = if (length(unique(hits$n05[hits$version == levels(hits$version)[3]])) == 1) "the same three counts appear under every\ngene-set convention tested" else "uncorrected versions give zero under every\nconvention; the corrected count varies slightly") +
  theme_pub() +
  theme(axis.text.x = element_text(size = 7, lineheight = 0.9),
        legend.position = "top", legend.text = element_text(size = 7),
        legend.key.size = unit(6, "pt"), legend.box.margin = margin(0, 0, -6, 0))

## ---------------- c: logFC 散点 ----------------
g0 <- SETS[[1]]
A <- RES[[1]][[1]][g0, "logFC"]; B <- RES[[1]][[2]][g0, "logFC"]; Cc <- RES[[1]][[3]][g0, "logFC"]
fitAC <- lm(Cc ~ A); rAC <- cor(A, Cc); ciAC <- confint(fitAC)[2, ]
cat(sprintf("[Fig4c] original -> corrected: r = %.4f, slope = %.4f [%.4f, %.4f], scale change %+.1f%%\n",
            rAC, coef(fitAC)[2], ciAC[1], ciAC[2], 100 * (coef(fitAC)[2] - 1)))
dC <- data.frame(A = A, C = Cc, hit = RES[[1]][[3]][g0, "adj.P.Val"] < 0.05)
pC <- ggplot(dC, aes(A, C)) +
  geom_abline(slope = 1, intercept = 0, linetype = 2, colour = "grey55", linewidth = 0.4) +
  geom_point(colour = COL_GREY, size = 0.28, alpha = 0.35) +
  geom_point(data = subset(dC, hit), colour = COL_HL, size = 0.9) +
  geom_abline(slope = coef(fitAC)[2], intercept = coef(fitAC)[1],
              colour = COL_ACC, linewidth = 0.55) +
  annotate("text", x = -Inf, y = Inf, hjust = -0.06, vjust = 1.25, size = TXT, colour = COL_MUTED,
           label = sprintf("r = %.4f\nOLS slope = %.4f [%.4f, %.4f]\nscale change %+.1f%%",
                           rAC, coef(fitAC)[2], ciAC[1], ciAC[2], 100 * (coef(fitAC)[2] - 1)),
           lineheight = 1.15) +
  annotate("text", x = 4.3, y = -5.4, hjust = 1, size = TXT, colour = "grey45",
           label = "dashed: y = x        solid: fitted") +
  labs(x = "logFC, 91 original labels", y = "logFC, corrected labels",
       title = "C   Correlation and slope of logFC estimates",
       subtitle = sprintf("%s genes, intersection set;\nred = the %d exploratory candidates",
                          format(length(g0), big.mark = ","), sum(dC$hit))) +
  theme_pub()

## ---------------- d: FDR 排序曲线 ----------------
dD <- do.call(rbind, lapply(names(V), function(vn) {
  f <- sort(RES[[1]][[vn]]$adj.P.Val)
  data.frame(version = vn, rank = seq_along(f), fdr = f) }))
dD$version <- factor(dD$version, levels = names(V))
dD <- subset(dD, rank <= 400)
labD <- do.call(rbind, lapply(names(V), function(vn)
  data.frame(version = vn, minFDR = min(RES[[1]][[vn]]$adj.P.Val),
             n05 = sum(RES[[1]][[vn]]$adj.P.Val < 0.05))))
labD$version <- factor(labD$version, levels = names(V))
cat("[Fig4d] minimum FDR on the intersection set: ",
    paste(sprintf("%s = %.4f (n<0.05 = %d)", gsub("\n", " ", labD$version), labD$minFDR, labD$n05),
          collapse = " ; "), "\n")
pD <- ggplot(dD, aes(rank, fdr, colour = version)) +
  annotate("rect", xmin = -Inf, xmax = Inf, ymin = 0.0002, ymax = 0.05,
           fill = "#B2182B", alpha = 0.07) +
  geom_hline(yintercept = 0.05, linetype = 2, colour = COL_HL, linewidth = 0.4) +
  geom_hline(yintercept = 0.10, linetype = 3, colour = "grey55", linewidth = 0.4) +
  geom_step(aes(linewidth = version, linetype = version)) +
  # --- v0.5 订正 (E2 目视检查 F-A2, 2026-08-29) ---
  # 原写法把「FDR = 0.10」放在 x=400(右端)、y=0.105: 实测「90, orphan removed」浅蓝曲线在
  # rank>170 已越过 FDR 0.10, 含文字的 77 个像素列中 65 列(84%)被蓝线穿过 —— 违反作图规范
  # 第 (1) 项(文字被其它图层覆盖)。
  # 改法: 依据本脚本自算的 n10(三个版本越过 0.10 的秩 = 203 / 170 / 737), rank<150 时三条曲线
  # 全部位于 0.10 之下, 面板左上为空白区, 故把标注左移到 x=6 并贴 0.10 参考线上方;
  # 两个参考线标注一并改为不透明白底(border.colour=NA 无边框), 曲线即便逼近也不会压到字。
  annotate("label", x = 400, y = 0.055, hjust = 1, vjust = 0, size = TXT, colour = COL_HL,
           label = "FDR = 0.05", fill = "white",
           border.colour = NA, label.padding = unit(1.2, "pt"), label.r = unit(0, "pt")) +
  annotate("label", x = 6, y = 0.112, hjust = 0, vjust = 0, size = TXT, colour = "grey45",
           label = "FDR = 0.10", fill = "white",
           border.colour = NA, label.padding = unit(1.2, "pt"), label.r = unit(0, "pt")) +
  scale_colour_manual(values = c("#9AA5B1", "#7FA8C9", "#B2182B"), name = NULL,
                      labels = c("91 original", "90, orphan removed", "90, + 3 corrected")) +
  scale_linewidth_manual(values = c(1.0, 0.5, 0.6), guide = "none") +
  scale_linetype_manual(values = c("solid", "22", "solid"), guide = "none") +
  scale_y_log10(limits = c(0.008, 1)) +
  labs(x = "Genes ranked by FDR (first 400)", y = "Adjusted P (FDR), log scale",
       title = "D   FDR-ranked curves of three label versions",
       subtitle = "the two uncorrected curves nearly coincide; only\nthe corrected version crosses FDR 0.05") +
  theme_pub() +
  theme(legend.position = c(0.99, 0.02), legend.justification = c(1, 0),
        legend.text = element_text(size = 7, lineheight = 0.85),
        legend.key.size = unit(6, "pt"))

## ---------------- e: 斜率森林图 ----------------
cmp <- list(list("both steps", A, Cc),
            list("correction only", B, Cc),
            list("orphan removal only", A, B))
dE <- do.call(rbind, lapply(cmp, function(z) {
  m <- lm(z[[3]] ~ z[[2]]); ci <- confint(m)[2, ]
  data.frame(cmp = z[[1]], r = cor(z[[2]], z[[3]]), slope = unname(coef(m)[2]),
             lo = ci[1], hi = ci[2], stringsAsFactors = FALSE) }))
dE$cmp  <- factor(dE$cmp, levels = rev(dE$cmp))
dE$labx <- ifelse(dE$slope > 1.01, dE$lo - 0.0009, dE$hi + 0.0009)   # 2026-12-08: 标签放 CI 外侧，不压虚线、不出面板
dE$hj   <- ifelse(dE$slope > 1.01, 1, 0)
cat("[Fig4e] regression slopes (dependent variable listed second):\n")
print(dE, row.names = FALSE)
pE <- ggplot(dE, aes(slope, cmp)) +
  geom_vline(xintercept = 1, linetype = 2, colour = "grey55", linewidth = 0.4) +
  geom_errorbarh(aes(xmin = lo, xmax = hi), height = 0.14, colour = COL_ACC, linewidth = 0.5) +
  geom_point(size = 2.0, colour = COL_ACC) +
  geom_text(aes(x = labx, hjust = hj, label = sprintf("%.4f  [%.4f, %.4f]   r = %.4f", slope, lo, hi, r)),
            vjust = 0.5, size = TXT, colour = "grey25") +
  scale_x_continuous(limits = c(0.9955, 1.0435)) +
  scale_y_discrete(expand = expansion(add = c(0.5, 0.5))) +
  labs(x = "OLS slope of the later version on the earlier one", y = NULL,
       title = "E   Which step changes the effect scale",
       subtitle = sprintf("removing the orphan leaves the scale untouched; correcting the three assignments raises it by %.1f%%", 100 * (dE$slope[dE$cmp == "correction only"] - 1))) +
  theme_pub() + theme(axis.text.y = element_text(size = 7))

fig <- (pA | pB) / (pC | pD) / wrap_elements(full = pE) +
  plot_layout(heights = c(1, 1.15, 0.52)) +
  plot_annotation(caption = paste0(
    "All values recomputed from the raw count matrix with one unchanged pipeline (libraries -> field trees by summing raw counts -> TMM log-CPM ->\n",
    "equally weighted garden means -> limma moderated t) applied to three label versions. Hits at FDR < 0.05 are exploratory candidates."),
    theme = theme(plot.caption = element_text(size = 7, colour = "grey38", hjust = 0, lineheight = 1.3),
                  plot.margin = margin(2, 4, 3, 4)))
save_fig(fig, "Fig4_before_after_correction", width = 170/25.4, height = 8.85)
write.table(transform(hits, version = gsub("\n", " ", version), set = gsub("\n", " ", set)), file.path(OUT, "fig4_hits.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
write.table(dE[, c("cmp", "r", "slope", "lo", "hi")], file.path(OUT, "fig4_slopes.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
cors <- c(AB = cor(A, B), AC = cor(A, Cc), BC = cor(B, Cc)); cat(sprintf("[Fig4] logFC r across versions: %s\n", paste(sprintf("%s=%.4f", names(cors), cors), collapse = " ")))
g3 <- rownames(RES[[1]][[3]])[RES[[1]][[3]]$adj.P.Val < 0.05]; writeLines(g3, file.path(OUT, "candidates_fullswap_intersection.txt"))
writeLines(capture.output(sessionInfo()), file.path(OUT, "sessionInfo_fig4.txt"))
