#!/usr/bin/env Rscript
# 2026-11-15：面板标号改为大写粗体；其余同源脚本。
# =============================================================================
# Fig. 2  RNA-derived genotype fingerprint distance across the 90 leaf libraries,
#         and the decision partition of the repeat-sampled design
#   a  90 x 90 pairwise genotype discordance, split by garden (ComplexHeatmap)
#   b  30 x 30 zoom on the two repeat-sampled gardens, split by REGISTERED tree,
#      with the pre-registered per-sample verdict (margin rule, +/-0.01)
# 全部数值现算自 gtcheck.txt (5,985 位点 x 165 样联合调用); 禁抄报告数字
# 措辞上限: verdict 是"与登记分组是否相容", 非"个体身份被确认"
# --- v0.3 订正 (2026-08-29) ---
#   (1) 面板 b 副标题原硬编码"五紧五松"与红标 8 个样本, 与现算真值 (6 紧 4 松 / 15 个非
#       Concordant) 不符 —— 该表述已撤回, 本版改为全部由 verdict/cohesion 现算,
#       杜绝硬编码文本与数据脱节;
#   (2) 图题/副标题/图注补足"样本单位与组织·株·库"的生物学含义 (纯数据图不加示意, 但
#       不得只剩统计符号);
#   (3) 图注明示 BL12 的双口径 —— 身份分析集 vs 表达分析集。
# =============================================================================
suppressMessages({library(ComplexHeatmap); library(circlize); library(grid)})
HERE <- dirname(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)))
source(file.path(HERE, "_fig_common.R"))
## --- 渲染确定性 (2026-08-29, 任务 figseed): 顶部固定 ambient RNG。
##     ggrepel 的 seed 缺省值为 NA, 届时它会用 sample.int() 从 ambient RNG 抽一个种子
##     (ggrepel 0.9.8 makeContent.textrepeltree 第 27-28 行), 故 ambient 不固定则出图不确定。
set.seed(20260829)

meta <- load_meta90()
inc  <- meta[meta$included, ]
gt   <- load_gtcheck()

## ---------- a: 90 x 90 ----------
ids90 <- inc$sample[order(inc$garden, inc$tree_registered, inc$sample)]
M90   <- disc_matrix(gt, ids90)
NS90  <- nsite_matrix(gt, ids90)
stopifnot("90x90 距离矩阵不得有缺失" = !any(is.na(M90)))
cat(sprintf("[Fig2a] 90 x 90 matrix; shared sites min = %.0f (pre-registered floor 1,000)\n",
            min(NS90[upper.tri(NS90)])))
cat(sprintf("[Fig2a] discordance range %.4f - %.4f, median %.4f\n",
            min(M90[upper.tri(M90)]), max(M90[upper.tri(M90)]), median(M90[upper.tri(M90)])))

g90 <- inc$garden[match(ids90, inc$sample)]
t90 <- inc$type  [match(ids90, inc$sample)]
col_fun <- colorRamp2(c(0, 0.10, 0.25, 0.45), c("#08306B", "#4393C3", "#F7F7F7", "#B2182B"))

hl_lab <- ifelse(ids90 %in% c("BL3", "KL9"), ids90, "")
ha_top <- HeatmapAnnotation(
  Type   = t90, Garden = factor(as.character(g90), levels = GARDEN_ORD),
  col = list(Garden = PAL_GARDEN, Type = PAL_TYPE),
  annotation_name_gp = gpar(fontsize = 7), simple_anno_size = unit(2.6, "mm"),
  annotation_legend_param = list(
    Garden = list(title_gp = gpar(fontsize = 7, fontface = "bold"), labels_gp = gpar(fontsize = 7),
                  grid_height = unit(2.7, "mm"), grid_width = unit(2.7, "mm")),
    Type   = list(title_gp = gpar(fontsize = 7, fontface = "bold"), labels_gp = gpar(fontsize = 7),
                  grid_height = unit(2.7, "mm"), grid_width = unit(2.7, "mm"))))
ha_right <- rowAnnotation(
  conflict = anno_mark(at = which(hl_lab != ""), labels = hl_lab[hl_lab != ""],
                       labels_gp = gpar(fontsize = 7, col = COL_HL), side = "right",
                       link_gp = gpar(col = COL_HL, lwd = 0.7), padding = unit(1.5, "mm")))

hm_a <- Heatmap(
  M90, name = "Genotype\ndiscordance", col = col_fun,
  cluster_rows = FALSE, cluster_columns = FALSE,
  row_split = g90, column_split = g90,
  row_title_gp = gpar(fontsize = 7), column_title_gp = gpar(fontsize = 7),
  row_title_rot = 0, column_title_rot = 90,
  row_gap = unit(0.6, "mm"), column_gap = unit(0.6, "mm"),
  border = "grey60", border_gp = gpar(lwd = 0.4),
  show_row_names = FALSE, show_column_names = FALSE,
  top_annotation = ha_top, right_annotation = ha_right,
  heatmap_legend_param = list(title_gp = gpar(fontsize = 7, fontface = "bold"),
                              labels_gp = gpar(fontsize = 7),
                              legend_height = unit(16, "mm"), grid_width = unit(2.8, "mm")))

## ---------- b: 30 x 30 同株设计 (含 BL12, 与预注册的 P-A 集合一致) ----------
TRUTH <- list(
  BW_j = c("BL1","BL2","BL3"),   BW_k = c("BL4","BL5","BL6"),
  BW_l = c("BL7","BL8","BL9"),   BW_m = c("BL10","BL11","BL12"),
  BW_n = c("BL13","BL14","BL15"),
  KLS_1 = c("KL1","KL6","KL11"), KLS_2 = c("KL2","KL7","KL12"),
  KLS_3 = c("KL3","KL8","KL13"), KLS_4 = c("KL4","KL9","KL14"),
  KLS_5 = c("KL5","KL10","KL15"))
ids30  <- unlist(TRUTH, use.names = FALSE)
grp30  <- rep(names(TRUTH), lengths(TRUTH))
gar30  <- ifelse(startsWith(grp30, "BW"), "Bangwai", "Kunlushan")
tree_lab <- setNames(paste0(ifelse(startsWith(names(TRUTH), "BW"), "B", "K"),
                           c(1:5, 1:5)), names(TRUTH))
M30 <- disc_matrix(gt, ids30)
NS30 <- nsite_matrix(gt, ids30)
stopifnot("30x30 距离矩阵不得有缺失" = !any(is.na(M30)))
cat(sprintf("[Fig2b] min shared sites among the 30 = %.0f (pre-registered floor 1,000)\n",
            min(NS30[upper.tri(NS30)])))

# 预注册 margin 规则现算: margin = min(到同园他株) - max(到本株同伴)
verdict <- character(length(ids30)); margin <- numeric(length(ids30))
for (i in seq_along(ids30)) {
  s <- ids30[i]; g <- grp30[i]
  mates  <- setdiff(TRUTH[[g]], s)
  others <- ids30[gar30 == gar30[i] & grp30 != g]
  mx <- max(M30[s, mates]); mn <- min(M30[s, others])
  margin[i]  <- mn - mx
  verdict[i] <- if (margin[i] >  0.01) "Concordant" else
                if (margin[i] < -0.01) "Discordant" else "Undecided"
}
names(margin) <- ids30
# 每株内聚度现算 (订正: 实测 6 紧 4 松, 0.0208 与 0.2293 之间完全为空)
coh30   <- sapply(names(TRUTH), function(k) {
  g <- TRUTH[[k]]; median(M30[g, g][upper.tri(diag(length(g)))]) })
n_tight <- sum(coh30 < 0.05); n_loose <- sum(coh30 > 0.05)
coh_hi  <- max(coh30[coh30 < 0.05]); coh_lo <- min(coh30[coh30 > 0.05])
stopifnot("内聚度必须双峰: 0.05 阈值两侧不得为空" = n_tight > 0 && n_loose > 0,
          "内聚度分组数必须为 10" = n_tight + n_loose == 10)
nonconc <- ids30[verdict != "Concordant"]
cat(sprintf("[Fig2b] per-tree cohesion: %d tight (max %.4f) / %d loose (min %.4f); gap is empty\n",
            n_tight, coh_hi, n_loose, coh_lo))
cat(sprintf("[Fig2b] non-concordant libraries (n = %d): %s\n",
            length(nonconc), paste(nonconc, collapse = ", ")))
cat("[Fig2b] verdict counts (recomputed): ",
    paste(sprintf("%s=%d", names(table(verdict)), as.integer(table(verdict))), collapse = "  "), "\n")
cat(sprintf("[Fig2b] margin range %.4f .. %.4f\n", min(margin), max(margin)))

ha30_top <- HeatmapAnnotation(
  Verdict = verdict, Garden = gar30,
  col = list(Verdict = PAL_STATE, Garden = PAL_GARDEN[c("Bangwai", "Kunlushan")]),
  annotation_name_gp = gpar(fontsize = 7), simple_anno_size = unit(2.6, "mm"),
  annotation_legend_param = list(
    Verdict = list(title = "Verdict vs\nregistered tree",
                   title_gp = gpar(fontsize = 7, fontface = "bold"), labels_gp = gpar(fontsize = 7),
                   grid_height = unit(2.7, "mm"), grid_width = unit(2.7, "mm")),
    Garden  = list(title_gp = gpar(fontsize = 7, fontface = "bold"), labels_gp = gpar(fontsize = 7),
                   grid_height = unit(2.7, "mm"), grid_width = unit(2.7, "mm"))))
rn <- ids30
# 红标 = 现算的非 Concordant 库 (旧版硬编码 8 个, 与副标题所述不符, v0.3 订正)
rn_col <- ifelse(verdict != "Concordant", COL_HL, "grey25")

hm_b <- Heatmap(
  M30, name = "Genotype\ndiscordance ", col = col_fun,
  cluster_rows = FALSE, cluster_columns = FALSE,
  row_split = factor(tree_lab[grp30], levels = tree_lab),
  column_split = factor(tree_lab[grp30], levels = tree_lab),
  row_title_gp = gpar(fontsize = 7), column_title_gp = gpar(fontsize = 7),
  row_title_rot = 0, column_title_rot = 90,
  row_gap = unit(0.7, "mm"), column_gap = unit(0.7, "mm"),
  border = "grey60", border_gp = gpar(lwd = 0.4),
  show_row_names = TRUE, row_names_gp = gpar(fontsize = 7, col = rn_col),
  row_names_side = "right", show_column_names = FALSE,
  top_annotation = ha30_top, show_heatmap_legend = FALSE)

## ---------- 落盘 ----------
draw_fig <- function() {
  grid.newpage()
  pushViewport(viewport(layout = grid.layout(2, 1,
    heights = unit(c(1, 1.08), c("null", "null")))))   # 2026-12-08 GigaScience: 7 pt 行名需更高的 b 块；图内说明已全部写在图注
  # ---- a ----
  pushViewport(viewport(layout.pos.row = 1))
  grid.text("A   Pairwise genotype discordance among the 90 leaf RNA libraries",
            x = unit(2, "mm"), y = unit(1, "npc") - unit(2.0, "mm"),
            just = c("left", "top"), gp = gpar(fontsize = 7, fontface = "bold"))
  grid.text("Rows and columns are leaf libraries; diagonal blocks are gardens.",
            x = unit(2, "mm"), y = unit(1, "npc") - unit(5.8, "mm"),
            just = c("left", "top"), gp = gpar(fontsize = 7, col = COL_MUTED, lineheight = 1.25))
  pushViewport(viewport(y = 0, height = unit(1, "npc") - unit(10, "mm"), just = "bottom"))
  draw(hm_a, newpage = FALSE, merge_legend = TRUE,
       heatmap_legend_side = "right", annotation_legend_side = "right",
       padding = unit(c(1, 1, 1, 1), "mm"))
  popViewport(2)
  # ---- b ----
  pushViewport(viewport(layout.pos.row = 2))
  grid.text("B   Zoom: the 30 repeat-sampled leaf libraries, grouped by registered field tree",
            x = unit(2, "mm"), y = unit(1, "npc") - unit(1.5, "mm"),
            just = c("left", "top"), gp = gpar(fontsize = 7, fontface = "bold"))
  grid.text("Row labels are libraries (red: discordant or undecided verdict); block labels are the ten tagged trees.",
            x = unit(2, "mm"), y = unit(1, "npc") - unit(5.3, "mm"),
            just = c("left", "top"), gp = gpar(fontsize = 7, col = COL_MUTED, lineheight = 1.25))
  pushViewport(viewport(y = 0, height = unit(1, "npc") - unit(9, "mm"), just = "bottom"))
  draw(hm_b, newpage = FALSE, merge_legend = TRUE,
       heatmap_legend_side = "right", annotation_legend_side = "right",
       padding = unit(c(1, 1, 1, 1), "mm"))
  popViewport(2)
}
W <- 170/25.4; H <- 225/25.4   # 版面上限 170×225 mm（原 7.4×11.6 in = 188×295 mm）
cairo_pdf(file.path(OUT, "Fig2_fingerprint_heatmap.pdf"), width = W, height = H, family = FONT)
draw_fig(); invisible(dev.off())
png(file.path(OUT, "Fig2_fingerprint_heatmap.png"), width = W, height = H, units = "in", res = 600, type = "cairo", family = FONT)
draw_fig(); invisible(dev.off())
for (f in c("Fig2_fingerprint_heatmap.pdf", "Fig2_fingerprint_heatmap.png"))
  cat(sprintf("[saved] %s  %.0f KB\n", file.path(OUT, f), file.size(file.path(OUT, f)) / 1024))
