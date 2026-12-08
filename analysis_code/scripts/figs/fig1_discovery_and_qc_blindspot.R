#!/usr/bin/env Rscript
# 2026-11-15：面板标号改为大写粗体；其余同源脚本。
# =============================================================================
# Fig. 1  How the identity error was found, and why routine QC could not see it
#   A  Sample chain from field to delivered file, with the steps at which identity can break
#      (includes the biological schematic: one-bud-two-leaves shoot -> tube -> library -> file)
#   B  Routine QC #1: unique mapping rate            (real data, 88/90 leaf libraries)
#   C  Routine QC #2: library size / sequencing depth(real data, 88/90 leaf libraries)
#   D  Routine QC #3: expression PCA                 (real data, 90 leaf libraries)
# 全部为真实数据现算; 高亮 BL3 / KL9 = 由 RNA 基因型指纹判定与登记树号冲突的两个样本
# POLICY_QUOTE_ONLY / DO_NOT_RENDER (措辞上限):
#   禁止在稿件正文、图题、表注、输出文本中使用该表述 —— "DNA confirmed" / "DNA-arbitrated"。
#   本行仅为引述禁令条文, 不是主张; 禁语扫描应列为 policy quote in source comments, 不计入违规命中。
# =============================================================================
suppressMessages({library(ggplot2); library(patchwork); library(ggrepel); library(edgeR)})
HERE <- dirname(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)))
source(file.path(HERE, "_fig_common.R"))
## --- 渲染确定性 (2026-08-29, 任务 figseed): 顶部固定 ambient RNG。
##     ggrepel 的 seed 缺省值为 NA, 届时它会用 sample.int() 从 ambient RNG 抽一个种子
##     (ggrepel 0.9.8 makeContent.textrepeltree 第 27-28 行), 故 ambient 不固定则出图不确定。
set.seed(20260829)

HL   <- c("BL3", "KL9")
meta <- load_meta90(); inc <- meta[meta$included, ]

## ============================ Panel A ==================================
seg <- function(x, xend, y, yend, ...) annotate("segment", x=x, xend=xend, y=y, yend=yend, ...)
steps <- c("Field sampling\n& hand tagging", "Bagging\n& cold transport",
           "Lab aliquoting\n& RNA extraction", "Vendor intake\n& re-coding",
           "Sequencing\n& file naming", "Delivery\n& renaming")
risk  <- c(TRUE, TRUE, TRUE, TRUE, FALSE, TRUE)
dA <- data.frame(x = seq_along(steps), lab = steps, risk = risk)

# 生物学示意: 一芽二叶茶梢 (茎 + 顶芽 + 两片对生叶), 画在链路起点并与链路相连
budx <- 0.25
leaf_poly <- function(cx, cy, len, wid, ang) {
  t <- seq(0, 2 * pi, length.out = 120)
  # 叶形: 长轴 len 的双凸透镜, 尖端在两侧
  u <- len / 2 * cos(t); v <- wid / 2 * sin(t) * (1 - 0.35 * cos(t)^2)
  data.frame(x = cx + u * cos(ang) - v * sin(ang),
             y = cy + u * sin(ang) + v * cos(ang))
}
stem  <- data.frame(x = c(budx, budx), y = c(0.50, 0.88))
leafL <- leaf_poly(budx - 0.155, 0.68, 0.34, 0.135,  2.55)
leafR <- leaf_poly(budx + 0.155, 0.60, 0.34, 0.135, -0.59)
veinL <- data.frame(x = c(budx - 0.02, budx - 0.29), y = c(0.71, 0.65))
veinR <- data.frame(x = c(budx + 0.02, budx + 0.29), y = c(0.63, 0.57))

pA <- ggplot() +
  geom_path(data = stem, aes(x, y), colour = "#3F6E3F", linewidth = 0.8) +
  geom_polygon(data = leafL, aes(x, y), fill = "#8FB573", colour = "#3F6E3F", linewidth = 0.3) +
  geom_polygon(data = leafR, aes(x, y), fill = "#A9C98E", colour = "#3F6E3F", linewidth = 0.3) +
  geom_path(data = veinL, aes(x, y), colour = "#3F6E3F", linewidth = 0.25) +
  geom_path(data = veinR, aes(x, y), colour = "#3F6E3F", linewidth = 0.25) +
  annotate("point", x = budx, y = 0.905, size = 1.9, colour = "#5C8A3C") +
  annotate("text", x = budx, y = 0.965, label = "one bud, two leaves", size = TXT,
           colour = "#3F6E3F", vjust = 0) +
  annotate("curve", x = budx + 0.05, xend = 0.80, y = 0.47, yend = 0.43,
           curvature = -0.25, colour = "grey72", linewidth = 0.45,
           arrow = arrow(length = unit(4, "pt"), type = "closed")) +
  geom_segment(data = dA[-nrow(dA), ], aes(x = x, xend = x + 1, y = 0.42, yend = 0.42),
               colour = "grey72", linewidth = 0.45,
               arrow = arrow(length = unit(4, "pt"), type = "closed")) +
  geom_point(data = dA, aes(x, 0.42, colour = risk), size = 4.0) +
  geom_point(data = dA[dA$risk, ], aes(x, 0.42), shape = 21, size = 6.2,
             colour = COL_HL, fill = NA, stroke = 0.35) +
  geom_text(data = dA, aes(x, 0.235, label = lab), size = TXT, lineheight = 0.95,
            colour = "grey15", vjust = 1) +
  annotate("text", x = 0.95, y = 1.00, hjust = 0, size = TXT, colour = COL_HL,
           label = "red ring: identity can break here (manual transcription, mis-bagging, code remapping)") +
  annotate("segment", x = 4.55, xend = 6.45, y = 0.70, yend = 0.70, colour = "grey45", linewidth = 0.35) +
  annotate("segment", x = 4.55, xend = 4.55, y = 0.70, yend = 0.53, colour = "grey45", linewidth = 0.35) +
  annotate("segment", x = 6.45, xend = 6.45, y = 0.70, yend = 0.53, colour = "grey45", linewidth = 0.35) +
  annotate("text", x = 5.5, y = 0.755, size = TXT, colour = "grey30", vjust = 0,
           label = "routine QC inspects only data produced downstream of here") +
  scale_colour_manual(values = c(`TRUE` = COL_HL, `FALSE` = "#7BA05B"), guide = "none") +
  scale_y_continuous(limits = c(-0.10, 1.14)) +
  scale_x_continuous(limits = c(-0.08, 6.80)) +
  labs(title = "A   Field-to-file sample chain") +
  theme_void(base_size = 7, base_family = FONT) +
  theme(plot.title = element_text(face = "bold", size = 7, hjust = 0, margin = margin(b = 1)),
        plot.margin = margin(4, 6, 0, 5))

## ====================== 真实 QC 数据装载 ==============================
al <- read.delim(P$align, stringsAsFactors = FALSE)
names(al)[1:3] <- c("sample", "reads", "uniq")
brg <- read.csv(P$bridge, stringsAsFactors = FALSE, fileEncoding = "UTF-8")
r2m <- setNames(brg$原始采样编号, brg$华大交付名)
al$sample <- ifelse(al$sample %in% names(r2m), r2m[al$sample], al$sample)
qc <- merge(inc[, c("sample", "garden", "type")], al[, c("sample", "reads", "uniq")], by = "sample")
qc$grp <- ifelse(qc$sample %in% HL, "Identity conflict", "Other leaf libraries")
cat(sprintf("[Fig1] mapping/depth available for %d of %d leaf libraries (missing: %s)\n",
            nrow(qc), nrow(inc), paste(setdiff(inc$sample, qc$sample), collapse = ", ")))
cat(sprintf("[Fig1] unique mapping rate: median %.2f%%, range %.2f-%.2f%%; BL3=%.2f%%, KL9=%.2f%%\n",
            median(qc$uniq), min(qc$uniq), max(qc$uniq),
            qc$uniq[qc$sample == "BL3"], qc$uniq[qc$sample == "KL9"]))
cat(sprintf("[Fig1] library size (M reads): median %.1f, range %.1f-%.1f; BL3=%.1f, KL9=%.1f\n",
            median(qc$reads)/1e6, min(qc$reads)/1e6, max(qc$reads)/1e6,
            qc$reads[qc$sample == "BL3"]/1e6, qc$reads[qc$sample == "KL9"]/1e6))
pct_rank <- function(v, x) 100 * mean(v <= x)
cat(sprintf("[Fig1] percentile of BL3/KL9 -- mapping %.0f%%/%.0f%%, depth %.0f%%/%.0f%%\n",
            pct_rank(qc$uniq, qc$uniq[qc$sample=="BL3"]), pct_rank(qc$uniq, qc$uniq[qc$sample=="KL9"]),
            pct_rank(qc$reads, qc$reads[qc$sample=="BL3"]), pct_rank(qc$reads, qc$reads[qc$sample=="KL9"])))

qc_panel <- function(d, yv, ylab, ttl, sub) {
  d$y <- d[[yv]]
  ggplot(d, aes(x = 1, y = y)) +
    geom_violin(fill = "grey92", colour = NA, width = 0.85) +
    geom_boxplot(width = 0.10, outlier.shape = NA, fill = "white",
                 colour = "grey45", linewidth = 0.3) +
    ## 渲染确定性 (2026-08-29): 原 geom_jitter 未设 seed, 每次渲染点位不同
    ##   (实测 run1/run2 差 24332 px / 79 个差异区)。改用 position_jitter(seed=) 固定。
    geom_point(data = subset(d, grp != "Identity conflict"),
               position = position_jitter(width = 0.20, height = 0, seed = 20260829),
               size = 0.6, colour = COL_GREY, alpha = 0.8) +
    geom_point(data = subset(d, grp == "Identity conflict"),
               size = 2.0, colour = COL_HL) +
    ggrepel::geom_text_repel(data = subset(d, grp == "Identity conflict"),
                             aes(label = sample), size = TXT, colour = COL_HL,
                             nudge_x = 0.42, direction = "y", segment.size = 0.25,
                             segment.colour = COL_HL, min.segment.length = 0, seed = 1) +
    scale_x_continuous(breaks = NULL, limits = c(0.45, 1.75)) +
    labs(x = NULL, y = ylab, title = ttl, subtitle = sub) +
    theme_pub()
}
bl3_p <- pct_rank(qc$uniq,  qc$uniq [qc$sample == "BL3"])
kl9_p <- pct_rank(qc$uniq,  qc$uniq [qc$sample == "KL9"])
bl3_d <- pct_rank(qc$reads, qc$reads[qc$sample == "BL3"])
kl9_d <- pct_rank(qc$reads, qc$reads[qc$sample == "KL9"])
pB <- qc_panel(qc, "uniq", "Unique mapping rate (%)",
               "B   Mapping rate",
               sprintf("minimum %.1f%%;\nBL3 %.0fth pct, KL9 highest of 88", min(qc$uniq), bl3_p))
qc$readsM <- qc$reads / 1e6
pC <- qc_panel(qc, "readsM", "Library size (million reads)",
               "C   Sequencing depth",
               sprintf("BL3 %.0fth pct, KL9 %.0fth pct", bl3_d, kl9_d))

## ---------------------------- Panel D: PCA ----------------------------
cnt <- read.delim(P$counts, comment.char = "#", check.names = FALSE)
rownames(cnt) <- cnt$Geneid
mat <- as.matrix(cnt[, -(1:6)])
colnames(mat) <- sub("\\.sorted\\.bam$", "", basename(colnames(mat)))
colnames(mat) <- ifelse(colnames(mat) %in% names(r2m), r2m[colnames(mat)], colnames(mat))
leaf90 <- intersect(inc$sample, colnames(mat))
stopifnot("counts 中应能取到 90 个叶样本 (该文件同时含根样本, 必须按冻结表筛)" = length(leaf90) == 90)
mat <- mat[, leaf90, drop = FALSE]
y  <- DGEList(mat); y <- y[filterByExpr(y), , keep.lib.sizes = FALSE]; y <- calcNormFactors(y)
lc <- cpm(y, log = TRUE, prior.count = 2)
pc <- prcomp(t(lc), scale. = FALSE)
ve <- 100 * pc$sdev^2 / sum(pc$sdev^2)
dD <- data.frame(sample = rownames(pc$x), PC1 = pc$x[, 1], PC2 = pc$x[, 2])
dD <- merge(dD, inc[, c("sample", "garden", "type")], by = "sample")
zsc <- function(v) (v - mean(v)) / sd(v)
dD$z1 <- zsc(dD$PC1); dD$z2 <- zsc(dD$PC2)
dD$hl <- dD$sample %in% HL
cat(sprintf("[Fig1] PCA on %d genes x %d leaf libraries; PC1 %.1f%%, PC2 %.1f%%\n",
            nrow(lc), ncol(lc), ve[1], ve[2]))
for (s in HL) cat(sprintf("[Fig1] %s PCA position: PC1 z = %+.2f, PC2 z = %+.2f (|z| < 2 = not an outlier)\n",
                          s, dD$z1[dD$sample == s], dD$z2[dD$sample == s]))
pD <- ggplot(dD, aes(PC1, PC2)) +
  geom_point(aes(fill = garden), shape = 21, size = 1.5, colour = "white", stroke = 0.2, alpha = 0.95) +
  geom_point(data = subset(dD, hl), shape = 21, size = 2.6, fill = NA,
             colour = COL_HL, stroke = 0.7) +
  # 2026-12-08: 7 pt 标签压到邻近数据点，改为向左上/右下引出（只改标签位置）
  ggrepel::geom_text_repel(data = subset(dD, hl), aes(label = sample), size = TXT,
                           colour = COL_HL, segment.size = 0.25, segment.colour = COL_HL,
                           nudge_x = ifelse(subset(dD, hl)$sample == "BL3", -28, 30),
                           nudge_y = ifelse(subset(dD, hl)$sample == "BL3", 20, -16),
                           min.segment.length = 0, box.padding = 0.3, point.padding = 0.3, seed = 2) +
  scale_fill_manual(values = PAL_GARDEN, name = "Garden") +
  labs(x = sprintf("PC1 (%.1f%%)", ve[1]), y = sprintf("PC2 (%.1f%%)", ve[2]),
       title = "D   Expression PCA",
       subtitle = "leading axes separate gardens;\nBL3 and KL9 lie within the cohort") +
  guides(fill = guide_legend(nrow = 3, byrow = TRUE, title.position = "top", override.aes = list(size = 1.9))) +
  theme_pub() +
  theme(legend.position = "bottom", legend.direction = "horizontal",
        legend.key.height = unit(7, "pt"), legend.box.margin = margin(-6, 0, -2, 0),
        legend.title = element_text(size = 7), legend.text = element_text(size = 7))

fig <- pA / (pB | pC | pD) +
  plot_layout(heights = c(0.60, 1)) +
  plot_annotation(
    caption = paste0(
      "Panels B-D: real data, six-garden Pu'er tea leaf transcriptome. B, C: n = ", nrow(qc),
      " of 90 libraries (alignment summary unavailable for ", paste(setdiff(inc$sample, qc$sample), collapse = ", "), ").\n",
      "D: all 90 libraries, ", nrow(lc), " expressed genes, TMM-normalised log-CPM. Percentiles are within-panel ranks of the 88 libraries with mapping data."),
    theme = theme(plot.caption = element_text(size = 7, colour = "grey38", hjust = 0, lineheight = 1.25),
                  plot.margin = margin(2, 4, 3, 4)))

save_fig(fig, "Fig1_discovery_and_QC_blindspot", width = 170/25.4, height = 6.3)
