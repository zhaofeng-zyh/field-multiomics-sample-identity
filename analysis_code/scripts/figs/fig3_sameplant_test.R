#!/usr/bin/env Rscript
# 2026-11-15：面板标号改为大写粗体；其余同源脚本。
# =============================================================================
# Fig. 3  The pre-registered same-plant test: does the registered grouping
#         agree with the fingerprint distance structure?
#   a  Pairwise discordance by relationship (same plant / different plant, same
#      garden / different garden), with the descriptive within-garden AUC
#   b  Exhaustive within-garden permutation of the 15 libraries into 5 groups of 3
#      (1,401,400 partitions per garden), observed statistic marked
#   c  Per-tree cohesion vs separation -- the bimodality
#   d  Per-library margin waterfall against the frozen +/-0.01 decision band
# 一切数值现算自 gtcheck.txt; pa_result.json 只用于交叉核对, 不作为数值来源
# 措辞上限: 本检验只检查"登记分组与 RNA 距离结构是否相容", 不证明绝对个体身份
# --- v0.5 订正 (2026-08-29, E2 目视检查 F-A1) ---
#   面板 c 的「cohesion = separation」标注原沿虚线绘制并被数据点压住, 已平移到顶部空白区,
#   水平摆放 + 不透明白底; repel 加 ylim 上限。详见下方 pC 处注释。
# --- v0.3 订正 (2026-08-29) ---
#   (1) 本图不加生物学示意 (按图组整体满足), 但图题/轴名/图注必须写清样本单位与
#       组织·株·库的生物学含义, 不得只剩统计符号 —— 全部轴名与副标题据此重写;
#   (2) 图注明示 BL12 的双口径 (身份分析集 vs 表达分析集)。
# =============================================================================
suppressMessages({library(ggplot2); library(patchwork); library(ggrepel); library(jsonlite)})
HERE <- dirname(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)))
source(file.path(HERE, "_fig_common.R"))
## --- 渲染确定性 (2026-08-29, 任务 figseed): 顶部固定 ambient RNG。
##     ggrepel 的 seed 缺省值为 NA, 届时它会用 sample.int() 从 ambient RNG 抽一个种子
##     (ggrepel 0.9.8 makeContent.textrepeltree 第 27-28 行), 故 ambient 不固定则出图不确定。
set.seed(20260829)

TRUTH <- list(
  BW_j = c("BL1","BL2","BL3"),   BW_k = c("BL4","BL5","BL6"),
  BW_l = c("BL7","BL8","BL9"),   BW_m = c("BL10","BL11","BL12"),
  BW_n = c("BL13","BL14","BL15"),
  KLS_1 = c("KL1","KL6","KL11"), KLS_2 = c("KL2","KL7","KL12"),
  KLS_3 = c("KL3","KL8","KL13"), KLS_4 = c("KL4","KL9","KL14"),
  KLS_5 = c("KL5","KL10","KL15"))
GARDEN_OF <- ifelse(startsWith(names(TRUTH), "BW"), "Bangwai", "Kunlushan")
names(GARDEN_OF) <- names(TRUTH)
TREE_LAB <- setNames(paste0(ifelse(startsWith(names(TRUTH), "BW"), "B", "K"), c(1:5, 1:5)), names(TRUTH))

gt   <- load_gtcheck()
ids  <- unlist(TRUTH, use.names = FALSE)
grp  <- rep(names(TRUTH), lengths(TRUTH))
gar  <- unname(GARDEN_OF[grp])
D    <- disc_matrix(gt, ids)
stopifnot(!any(is.na(D)))

## ---------------- a. 关系分层的 discordance ----------------
pr <- t(combn(length(ids), 2))
rel <- ifelse(grp[pr[, 1]] == grp[pr[, 2]], "Same plant\n(registered)",
       ifelse(gar[pr[, 1]] == gar[pr[, 2]], "Different plant,\nsame garden",
                                            "Different\ngarden"))
dA <- data.frame(rel = factor(rel, levels = c("Same plant\n(registered)",
                                              "Different plant,\nsame garden", "Different\ngarden")),
                 disc = D[pr], stringsAsFactors = FALSE)
n_by <- table(dA$rel)
cat(sprintf("[Fig3a] pair counts: %s\n", paste(sprintf("%s=%d", gsub("\n"," ",names(n_by)), as.integer(n_by)), collapse = "; ")))
med <- tapply(dA$disc, dA$rel, median)
cat(sprintf("[Fig3a] medians: %s\n", paste(sprintf("%s=%.4f", gsub("\n"," ",names(med)), med), collapse = "; ")))
pos <- dA$disc[dA$rel == levels(dA$rel)[1]]
negw <- dA$disc[dA$rel == levels(dA$rel)[2]]
auc <- mean(outer(pos, negw, "<") + 0.5 * outer(pos, negw, "=="))
cat(sprintf("[Fig3a] descriptive within-garden AUC (same plant vs different plant, same garden) = %.4f\n", auc))
cat(sprintf("[Fig3a] overlap: max same-plant %.4f vs min different-plant-same-garden %.4f -> separable = %s\n",
            max(pos), min(negw), max(pos) < min(negw)))

pA <- ggplot(dA, aes(rel, disc)) +
  geom_violin(aes(fill = rel), colour = NA, alpha = 0.30, width = 0.85) +
  geom_boxplot(width = 0.13, outlier.shape = NA, fill = "white", colour = "grey40", linewidth = 0.3) +
  # --- K3 可复现性修复 (2026-08-29): geom_jitter 原未设 seed, 每次渲染点位不同,
  #     致同一脚本两次出图的 PNG 逐像素不一致 (差分法曾在全图查出 15 个差异区, 14 个源于此)。
  #     改用 position_jitter(seed=) 固定抖动随机数, 使渲染确定化。seed 值登记在 receipt。
  geom_point(aes(colour = rel),
             position = position_jitter(width = 0.16, height = 0, seed = 20260829),
             size = 0.55, alpha = 0.75) +
  annotate("text", x = 1.5, y = 0.56, size = TXT, colour = COL_MUTED,
           label = sprintf("descriptive AUC = %.3f", auc)) +
  scale_fill_manual(values = c("#4393C3", "#B2182B", "#9AA5B1"), guide = "none") +
  scale_colour_manual(values = c("#2166AC", "#B2182B", "#6E7A87"), guide = "none") +
  scale_y_continuous(limits = c(0, 0.60), breaks = seq(0, 0.6, 0.1)) +
  labs(x = NULL, y = "Genotype discordance between two leaf libraries",
       title = "A   Discordance by registered relationship",
       subtitle = paste0("Unit = one leaf library (one shoot from one tagged tree);\n",
                         "a plant = one tagged field tree. 30 / 180 / 225 pairs.\n",
                         "The two within-garden distributions overlap.")) +
  theme_pub() + theme(axis.text.x = element_text(size = 7, lineheight = 0.9))

## ------------- b. 园内穷举置换 (15 -> 5 组 x 3) -------------
exact_partition_stats <- function(Dg) {
  n <- nrow(Dg); stopifnot(n == 15)
  out <- numeric(1401400L); k <- 0L
  rec2 <- function(rem, acc) {
    if (length(rem) == 3L) {
      k <<- k + 1L
      out[k] <<- acc + Dg[rem[1], rem[2]] + Dg[rem[1], rem[3]] + Dg[rem[2], rem[3]]
      return(invisible(NULL))
    }
    a <- rem[1L]; rest <- rem[-1L]
    cb <- combn(length(rest), 2L)
    for (j in seq_len(ncol(cb))) {
      b <- rest[cb[1, j]]; cc <- rest[cb[2, j]]
      rec2(rest[-c(cb[1, j], cb[2, j])], acc + Dg[a, b] + Dg[a, cc] + Dg[b, cc])
    }
  }
  rec2(seq_len(n), 0)
  stopifnot("穷举分区数必须等于 15!/(3!^5 5!) = 1,401,400" = k == 1401400L)
  out
}
obs_stat <- function(Dg, groups) sum(sapply(groups, function(g)
  sum(Dg[g, g][upper.tri(matrix(0, length(g), length(g)))])))

perm <- list()
for (G in c("Bangwai", "Kunlushan")) {
  gi  <- which(gar == G); sub <- ids[gi]
  Dg  <- D[sub, sub]
  grs <- lapply(names(TRUTH)[GARDEN_OF == G], function(k) match(TRUTH[[k]], sub))
  o   <- obs_stat(Dg, grs)
  t0  <- Sys.time()
  st  <- exact_partition_stats(Dg)
  nle <- sum(st <= o)
  # 预注册公式 (pa_prereg_v3.py L51): p = (#{stat <= observed} + 1) / (total + 1)
  p   <- (nle + 1) / (length(st) + 1)
  cat(sprintf("[Fig3b] %-10s observed = %.6f ; partitions = %s ; #<=obs = %d ; exact p = (%d+1)/(%s+1) = %.4g ; %.0fs\n",
              G, o, format(length(st), big.mark = ","), nle, nle,
              format(length(st), big.mark = ","), p,
              as.numeric(difftime(Sys.time(), t0, units = "secs"))))
  perm[[G]] <- list(stat = st, obs = o, p = p, n_le = nle)
}

dB <- do.call(rbind, lapply(names(perm), function(G)
  data.frame(garden = G, stat = perm[[G]]$stat)))
dB$garden <- factor(dB$garden, levels = c("Bangwai", "Kunlushan"))
dObs <- data.frame(garden = factor(names(perm), levels = c("Bangwai", "Kunlushan")),
                   obs = sapply(perm, `[[`, "obs"),
                   p   = sapply(perm, `[[`, "p"),
                   nle = sapply(perm, `[[`, "n_le"))
dObs$lab <- sprintf("observed = %.3f\nexact P = %.2e\n(%d of 1,401,400\npartitions <= observed)",
                    dObs$obs, dObs$p, dObs$nle)
pB <- ggplot(dB, aes(stat)) +
  geom_histogram(bins = 90, fill = COL_GREY, colour = NA) +
  geom_vline(data = dObs, aes(xintercept = obs), colour = COL_ACC, linewidth = 0.55) +
  geom_text(data = dObs, aes(x = obs, y = Inf, label = lab), inherit.aes = FALSE,
            hjust = -0.08, vjust = 1.15, size = TXT, colour = COL_ACC, lineheight = 1.1) +
  facet_wrap(~garden, nrow = 1, scales = "free") +
  scale_y_continuous(expand = expansion(mult = c(0, 0.30)),
                     labels = function(x) formatC(x, format = "d", big.mark = ",")) +
  labs(x = "Sum of within-group genotype discordance over the 5 groups of 3 leaf libraries",
       y = "Number of possible groupings (partitions)",
       title = "C   Exhaustive within-garden permutation of the registered tree grouping",
       subtitle = paste0("The registered grouping is 5 tagged trees x 3 leaf libraries each. Every way of splitting a garden's 15 libraries into ",
                         "5 groups of 3\n(1,401,400 partitions) is enumerated exactly")) +
  theme_pub() + theme(panel.spacing = unit(8, "pt"))

## ---------------- c. 每株内聚度与分离度 ----------------
coh <- sapply(names(TRUTH), function(k) {
  g <- TRUTH[[k]]; median(D[g, g][upper.tri(diag(length(g)))]) })
sep <- sapply(names(TRUTH), function(k) {
  g <- TRUTH[[k]]; o <- ids[gar == GARDEN_OF[k] & grp != k]; min(D[g, o]) })
dC <- data.frame(tree = TREE_LAB[names(TRUTH)], garden = unname(GARDEN_OF[names(TRUTH)]),
                 cohesion = coh, separation = sep, stringsAsFactors = FALSE)
dC$state <- ifelse(dC$cohesion < dC$separation, "Cohesive block", "Loose block")
cat("[Fig3c] per-tree cohesion (median within-group discordance):\n")
print(round(setNames(dC$cohesion, dC$tree), 4))
cat(sprintf("[Fig3c] bimodal: %d trees <= %.4f, %d trees >= %.4f, nothing between\n",
            sum(dC$cohesion < 0.05), max(dC$cohesion[dC$cohesion < 0.05]),
            sum(dC$cohesion > 0.05), min(dC$cohesion[dC$cohesion > 0.05])))
pC <- ggplot(dC, aes(cohesion, separation)) +
  geom_abline(slope = 1, intercept = 0, linetype = 2, colour = "grey60", linewidth = 0.35) +
  # --- v0.5 订正 (E2 目视检查 F-A1, 2026-08-29) ---
  # 原写法 annotate("text", x=0.055, y=0.045, angle=42): 标注沿虚线绘制, 实测 98% 文字像素
  # 落在虚线 3px 邻域内, 且 B2 深绿点与其 repel 引线压住 "si" 两字母 —— 违反作图规范
  # 第 (1)(2) 项(文字被图层覆盖 / 线条交叉)。
  # 改法: 平移到面板顶部无数据区并水平摆放。实测 10 株 separation 最大 0.2442, 故 y>=0.27
  # 全域无数据点; 参考线 y=x 在 y=0.2985 处位于 x=0.2985, 标注右缘定在 x=0.275, 与参考线
  # 保持约 0.014 x 单位(约 29 px @300dpi)的水平间隙, 既不接触又紧邻, 关联仍然明确。
  # 另加不透明白底(border.colour=NA 无边框, 1.2pt padding), 保证任何图层都不会压到字。
  annotate("label", x = 0.275, y = 0.2985, label = "cohesion = separation",
           hjust = 1, vjust = 0.5, size = TXT, colour = "grey45", fill = "white",
           border.colour = NA, label.padding = unit(1.2, "pt"), label.r = unit(0, "pt")) +
  geom_point(aes(fill = garden, shape = state), size = 2.2, colour = "grey25", stroke = 0.3) +
  # v0.5: 给 repel 加 ylim 上限, 防止 5 个左上聚簇点的标签被顶进新标注所在的顶部空白带
  ggrepel::geom_text_repel(aes(label = tree), size = TXT, colour = "grey20",
                           min.segment.length = 0, segment.size = 0.2, box.padding = 0.35,
                           ylim = c(NA, 0.272), seed = 3) +
  scale_fill_manual(values = PAL_GARDEN[c("Bangwai", "Kunlushan")], name = "Garden") +
  scale_shape_manual(values = c(`Cohesive block` = 21, `Loose block` = 24), name = NULL) +
  guides(fill = guide_legend(override.aes = list(shape = 21), order = 1),
         shape = guide_legend(order = 2)) +
  scale_x_continuous(limits = c(0, 0.45), expand = expansion(mult = 0.075)) +
  scale_y_continuous(limits = c(0, 0.30), expand = expansion(mult = 0.075)) +
  labs(x = "Cohesion: median discordance among the\n3 leaf libraries of one registered tree",
       y = "Separation: discordance to the\nnearest other tree in the same garden",
       title = "B   Per-tree cohesion and separation",
       subtitle = sprintf("One point = one tagged field tree (3 leaf libraries).\n%d registered trees are internally tight (median <= %.3f);\n%d are as internally distant as unrelated plants",
                          sum(dC$cohesion < 0.05), max(dC$cohesion[dC$cohesion < 0.05]), sum(dC$cohesion > 0.05))) +
  theme_pub() +
  theme(legend.position = c(0.99, 0.56), legend.justification = c(1, 1),
        legend.spacing.y = unit(1, "pt"), legend.title = element_text(size = 7),
        legend.text = element_text(size = 7))

## ---------------- d. 逐样本 margin ----------------
mg <- sapply(seq_along(ids), function(i) {
  s <- ids[i]; g <- grp[i]
  mates <- setdiff(TRUTH[[g]], s); others <- ids[gar == gar[i] & grp != g]
  min(D[s, others]) - max(D[s, mates]) })
dD <- data.frame(sample = ids, tree = TREE_LAB[grp], garden = gar, margin = mg,
                 stringsAsFactors = FALSE)
dD$verdict <- ifelse(dD$margin > 0.01, "Concordant",
              ifelse(dD$margin < -0.01, "Discordant", "Undecided"))
dD <- dD[order(dD$margin), ]; dD$rank <- seq_len(nrow(dD))
cat("[Fig3d] verdict counts (recomputed from gtcheck): ",
    paste(sprintf("%s=%d", names(table(dD$verdict)), as.integer(table(dD$verdict))), collapse = "  "), "\n")
pa <- fromJSON(P$pa)
cat(sprintf("[Fig3 cross-check vs frozen pa_result.json] verdicts %s ; Bangwai p %.6g vs %.6g ; Kunlushan p %.6g vs %.6g\n",
            paste(sprintf("%s=%d", names(pa$verdict_counts), unlist(pa$verdict_counts)), collapse = "/"),
            perm$Bangwai$p,  pa$within_garden_exact_permutation$p[1],
            perm$Kunlushan$p, pa$within_garden_exact_permutation$p[2]))

pD <- ggplot(dD, aes(rank, margin)) +
  annotate("rect", xmin = -Inf, xmax = Inf, ymin = -0.01, ymax = 0.01,
           fill = "#F4A582", alpha = 0.30) +
  geom_hline(yintercept = 0, colour = "grey70", linewidth = 0.3) +
  geom_segment(aes(xend = rank, yend = 0, colour = verdict), linewidth = 0.9) +
  geom_point(aes(colour = verdict), size = 1.1) +
  # 2026-12-08: 7 pt 下 repel 标签互挤，改为竖排、贴在棒端下方（各棒间距 > 字高，不会重叠）
  geom_text(data = subset(dD, verdict != "Concordant"),
            aes(y = pmin(margin, 0) - 0.012, label = sample, colour = verdict), size = TXT,
            angle = 90, hjust = 1, vjust = 0.5, show.legend = FALSE) +
  annotate("text", x = 1.0, y = 0.055, hjust = 0, vjust = 0, size = TXT, colour = "#B06A2E",
           label = "frozen decision band, +/- 0.01") +
  scale_colour_manual(values = PAL_STATE, name = NULL) +
  scale_x_continuous(breaks = NULL, expand = expansion(add = 0.8)) +
  scale_y_continuous(expand = expansion(mult = c(0.22, 0.05))) +
  labs(x = "The 30 repeat-sampled leaf libraries (10 tagged trees in 2 gardens), ordered by margin",
       y = "Decision margin\n(genotype discordance units)",
       title = "D   Per-library margin against the frozen decision rule",
       subtitle = sprintf("margin = discordance to nearest other tree in the same garden - discordance to the farthest library of its own registered tree\n%d concordant, %d discordant, %d undecided; all libraries above the 1,000 shared-site floor",
                          sum(dD$verdict == "Concordant"), sum(dD$verdict == "Discordant"),
                          sum(dD$verdict == "Undecided"))) +
  theme_pub() +
  theme(legend.position = c(0.02, 0.98), legend.justification = c(0, 1),
        legend.direction = "vertical")

# 2026-09-23: 曾试改为 a|b / c|d 阅读顺序，实测 d 图 30 根棒在半宽下标签互压，退回原版式 (a|c)/b/d
fig <- (pA | pC) / pB / pD +
  plot_layout(heights = c(1, 0.85, 0.95)) +
  plot_annotation(caption = paste0(
    "All values recomputed from bcftools gtcheck over the 5,985-site panel; they reproduce the frozen result file exactly.\n",
    "Exact P follows the frozen formula (n + 1) / (N + 1). BL12 (group B4) is retained in the frozen identity analysis set."),
    theme = theme(plot.caption = element_text(size = 7, colour = "grey38", hjust = 0, lineheight = 1.3),
                  plot.margin = margin(2, 4, 3, 4)))
save_fig(fig, "Fig3_sameplant_test", width = 170/25.4, height = 8.85)
