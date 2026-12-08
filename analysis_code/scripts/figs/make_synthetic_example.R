#!/usr/bin/env Rscript
# =============================================================================
# make_synthetic_example.R —— 生成 Figure 1-4 的【最小合成算例】
#
# ⚠️⚠️ 本脚本生成的一切都是 **合成数据 (SYNTHETIC)**，不是实测数据。⚠️⚠️
#   用途只有一个：让外部复现者在拿不到真实测序数据时，也能把 Fig1-4 的四个脚本
#   端到端跑通、并核对每一步的中间打印是否与代码逻辑一致。
#   真实数据的获取方式见 INPUT_CONTRACT.md 第四节（GSA/NGDC 登录号与释放条件）。
#
# 设计原则：
#   1. 只复制【已在稿件中公开的设计结构】——样本编号、六个茶园、组织/组学、
#      3 库/树的重复采样设计、被排除的孤儿库 BL12、两个被更正的库 BL3/KL9。
#      这些是论文正文报告的内容，不属未发表数据。
#   2. 一切【测量值】——基因型不一致度、比对率、测序深度、read counts——全部由本脚本
#      用固定随机种子生成，与真实数据无关，量级只求让代码路径走通。
#   3. 数据结构（列名、字段、编码、行列定义）严格照 INPUT_CONTRACT.md，
#      因此「能跑通合成算例」等价于「输入契约被正确实现」。
#
# 用法: Rscript make_synthetic_example.R [输出目录]
#       默认输出到 <code>/example_data_SYNTHETIC/
# =============================================================================
set.seed(20260902)                       # 固定种子：同一版本脚本产出逐字节可复现
SYN_TAG <- "SYNTHETIC EXAMPLE DATA - NOT REAL MEASUREMENTS - DO NOT USE FOR ANY SCIENTIFIC CLAIM"

args <- commandArgs(TRUE)
.here <- local({
  a <- commandArgs(FALSE); f <- sub("^--file=", "", a[grepl("^--file=", a)])
  if (length(f)) dirname(normalizePath(f[1], mustWork = FALSE)) else getwd()
})
OUTDIR <- if (length(args) >= 1) args[1] else
          normalizePath(file.path(.here, "..", "..", "example_data_SYNTHETIC"), mustWork = FALSE)
dir.create(OUTDIR, showWarnings = FALSE, recursive = TRUE)
cat("[synthetic] 输出目录:", OUTDIR, "\n")

## ============================ 1. 设计结构 ==================================
GARDEN <- c(BL = "邦崴", KL = "困鹿山", JL = "景迈", CL = "茶博园", NL = "牛洛河", ZL = "祖祥")
TYPE   <- c(BL = "古树", KL = "古树", JL = "古树", CL = "栽培型", NL = "栽培型", ZL = "栽培型")
N_LEAF <- c(BL = 15, KL = 15, JL = 16, CL = 15, NL = 15, ZL = 15)   # 合计 91

leaf_ids <- unlist(lapply(names(N_LEAF), function(p) paste0(p, seq_len(N_LEAF[[p]]))), use.names = FALSE)
stopifnot(length(leaf_ids) == 91)
pref <- sub("[0-9]+$", "", leaf_ids)

# 登记树（第一手田间登记）：BL 顺序三连、KL 交错三连、其余一库一树
reg_tree <- character(length(leaf_ids)); names(reg_tree) <- leaf_ids
for (k in 1:5) {
  reg_tree[paste0("BL", (3*k-2):(3*k))] <- sprintf("SYN-B-tree%d", k)
  reg_tree[paste0("KL", c(k, k + 5, k + 10))] <- sprintf("SYN-K-tree%d", k)
}
for (p in c("JL", "CL", "NL", "ZL"))
  reg_tree[paste0(p, seq_len(N_LEAF[[p]]))] <- sprintf("SYN-%s-tree%d", substr(p, 1, 1), seq_len(N_LEAF[[p]]))
stopifnot(!any(reg_tree == ""), length(unique(reg_tree)) == 71)

# 真实基因型簇（合成的"地面真值"）：默认=登记树；两个被更正的库归到别的树；孤儿自成一簇
gclust <- reg_tree
gclust["BL3"] <- "SYN-B-tree2"          # 与真实数据同构：园内更正
gclust["KL9"] <- "SYN-K-tree2"
gclust["BL12"] <- "SYN-B-orphan"        # 无登记树匹配
revised <- setNames(rep("", length(leaf_ids)), leaf_ids)
revised["BL3"] <- "SYN-B-tree2(SYNTHETIC-fingerprint-cluster)"
revised["KL9"] <- "SYN-K-tree2(SYNTHETIC-fingerprint-cluster)"
excluded <- "BL12"

root_ids <- paste0(c("BR","KR","JR","CR","NR","ZR"), rep(1:5, each = 6))
root_ids <- sort(unique(c(paste0("JR", c(2,3,6,10,13,17,21,23)), root_ids)))

## 厂商交付名桥接：景迈的 7 个叶库 + 8 个根库在交付时用厂商编号
bridge_leaf <- c("JL1","JL2","JL3","JL6","JL9","JL10","JL13")
bridge_root <- paste0("JR", c(2,3,6,10,13,17,21,23))
bridge_ids  <- c(bridge_leaf, bridge_root)
vendor_of   <- setNames(sprintf("SYNVND%07d", seq_along(bridge_ids)), bridge_ids)
delivered   <- function(x) ifelse(x %in% names(vendor_of), vendor_of[x], x)

## ============================ 2. frozen_map.csv ============================
mk_row <- function(id, tissue, omics) {
  p <- sub("[0-9]+$", "", id); p2 <- if (tissue == "叶") p else paste0(substr(p,1,1), "L")
  data.frame(
    原始样本ID = id, 园 = unname(GARDEN[[p2]]), 类型 = unname(TYPE[[p2]]),
    canonical树ID = if (tissue == "叶") paste0("SYN-", reg_tree[[id]]) else "SYN-root-tree",
    遗传分量ID = if (tissue == "叶") paste0("SYN-g-", gclust[[id]]) else "SYN-g-root",
    组织 = tissue, 组学 = omics,
    纳排状态 = if (id %in% excluded) "排除" else "纳入",
    纳排理由 = if (id %in% excluded) "SYNTHETIC: 无登记树匹配（孤儿库）" else "",
    锚点置信 = "SYNTHETIC", L1裁决来源 = "SYNTHETIC", 版本 = "SYNTHETIC_v1",
    第一手田间树_20260716 = if (tissue == "叶") reg_tree[[id]] else paste0("SYN-root-", id),
    修正树号_DNA_20260718 = if (tissue == "叶") revised[[id]] else "",
    stringsAsFactors = FALSE, check.names = FALSE)
}
frozen <- do.call(rbind, c(lapply(leaf_ids, mk_row, tissue = "叶", omics = "转录组"),
                           lapply(root_ids, mk_row, tissue = "根", omics = "转录组")))
# 契约要求带 UTF-8 BOM（_fig_common.R 用 fileEncoding="UTF-8-BOM" 读取）。
# 本文件【不能】带 "#" 注释行：read.csv 不识别注释，注释行会被当成表头。
# 合成标识改放同目录的 .SYNTHETIC_EXAMPLE 与 MANIFEST_SYNTHETIC.md，以及列 锚点置信/L1裁决来源/版本。
f_frozen <- file.path(OUTDIR, "frozen_map.csv")
csv_txt <- capture.output(write.csv(frozen, row.names = FALSE))
con <- file(f_frozen, open = "wb")
writeBin(as.raw(c(0xEF, 0xBB, 0xBF)), con)
writeBin(charToRaw(paste0(paste(csv_txt, collapse = "\n"), "\n")), con)
close(con)
cat(sprintf("[synthetic] frozen_map.csv: %d 行（叶转录组 %d，其中纳入 %d，排除 %s）\n",
            nrow(frozen), sum(frozen$组织 == "叶" & frozen$组学 == "转录组"),
            sum(frozen$组织 == "叶" & frozen$纳排状态 == "纳入"), excluded))

## ============================ 3. gtcheck.txt ===============================
## disc(a,b) = 1 - nMatch/nSites。同基因型簇 ~0.02；同园异簇 ~0.30；跨园 ~0.45。
## 孤儿库 BL12 对园内一切都取 ~0.30（使其判定落在 ±0.01 决策带内 => Undecided）。
gar_of <- setNames(GARDEN[sub("[0-9]+$", "", leaf_ids)], leaf_ids)
pairs  <- t(combn(leaf_ids, 2))
disc_of <- function(a, b) {
  if (gclust[[a]] == gclust[[b]]) return(0.020 + rnorm(1, 0, 0.0035))
  if (gar_of[[a]] == gar_of[[b]]) {
    if (a %in% excluded || b %in% excluded) return(0.300 + rnorm(1, 0, 0.0015))
    return(0.300 + rnorm(1, 0, 0.020))
  }
  0.450 + rnorm(1, 0, 0.020)
}
d <- vapply(seq_len(nrow(pairs)), function(i) disc_of(pairs[i,1], pairs[i,2]), numeric(1))
nsites <- 5000L + sample(0:900, nrow(pairs), replace = TRUE)      # 全部高于预注册下限 1000
nmatch <- as.integer(round(nsites * (1 - d)))
gt_lines <- c(
  paste0("# ", SYN_TAG),
  "# Emulates the DCv2 block of `bcftools gtcheck` output. Columns:",
  "#   [1]DCv2  [2]Query  [3]Genotyped  [4]Discordance  [5]-log P(HWE)  [6]nSites  [7]nMatches",
  "INFO\tsites-compared\t5985",
  sprintf("DCv2\t%s\t%s\t%.6e\t%.6e\t%d\t%d",
          delivered(pairs[,1]), delivered(pairs[,2]),
          d * nsites, runif(nrow(pairs), 0.7, 0.9), nsites, nmatch))
writeLines(gt_lines, file.path(OUTDIR, "gtcheck.txt"), useBytes = TRUE)
cat(sprintf("[synthetic] gtcheck.txt: %d 个 DCv2 配对（91 个叶库的全部两两组合）\n", nrow(pairs)))

## ============================ 4. align_summary.tsv =========================
uniq  <- pmin(pmax(rnorm(length(leaf_ids), 80.5, 1.6), 74), 87)
reads <- as.integer(pmax(rnorm(length(leaf_ids), 50e6, 8e6), 25e6))
al <- data.frame(样本 = delivered(leaf_ids), 总reads = reads,
                 唯一比对率 = round(uniq, 2), 多比对率 = round(runif(length(leaf_ids), 5, 12), 2),
                 stringsAsFactors = FALSE, check.names = FALSE)
write.table(al, file.path(OUTDIR, "align_summary.tsv"), sep = "\t",
            row.names = FALSE, quote = FALSE, fileEncoding = "UTF-8")
cat(sprintf("[synthetic] align_summary.tsv: %d 行\n", nrow(al)))

## ============================ 5. per_sample_QC.csv =========================
qc <- data.frame(
  sample = leaf_ids, garden = unname(gar_of[leaf_ids]), tissue = "叶",
  tree = unname(reg_tree[leaf_ids]), frozen_gN = unname(gclust[leaf_ids]),
  status = ifelse(leaf_ids %in% excluded, "排除", "纳入"),
  call_rate = round(runif(length(leaf_ids), 0.90, 0.99), 3),
  best_match = "SYNTHETIC", best_conc = round(runif(length(leaf_ids), 0.94, 0.99), 3),
  `2nd_match` = "SYNTHETIC", `2nd_conc` = round(runif(length(leaf_ids), 0.90, 0.96), 3),
  margin = round(runif(length(leaf_ids), 0.005, 0.05), 3), new_cluster = 0L,
  stringsAsFactors = FALSE, check.names = FALSE)
write.csv(qc, file.path(OUTDIR, "per_sample_QC.csv"), row.names = FALSE, fileEncoding = "UTF-8")

## ============================ 6. vendor_id_bridge.csv ======================
brg <- data.frame(
  华大交付名 = unname(vendor_of[bridge_ids]), 原始采样编号 = bridge_ids, 园 = "景迈",
  组织 = ifelse(bridge_ids %in% bridge_leaf, "叶", "根"),
  表达谱独立验证 = ifelse(bridge_ids %in% bridge_leaf, "叶", "根"),
  验证结果 = "SYNTHETIC", 证据来源 = "SYNTHETIC example - not a real vendor manifest",
  stringsAsFactors = FALSE, check.names = FALSE)
write.csv(brg, file.path(OUTDIR, "vendor_id_bridge.csv"), row.names = FALSE, fileEncoding = "UTF-8")
cat(sprintf("[synthetic] vendor_id_bridge.csv: %d 行（%d 叶 + %d 根）\n",
            nrow(brg), length(bridge_leaf), length(bridge_root)))

## ============================ 7. counts 矩阵 ===============================
NG <- 3000L
cols <- c(delivered(leaf_ids), delivered(root_ids))               # 叶 + 根，与真实文件同构
base <- 2 ^ runif(NG, 1, 11)
# 根库前缀是 BR/KR/... , 需先折回叶库前缀 BL/KL/... 才能查到园与类型
.pfx <- sub("[0-9]+$", "", c(leaf_ids, root_ids))
.pfx <- paste0(substr(.pfx, 1, 1), "L")
is_anc <- unname(TYPE[.pfx] == "古树")
stopifnot("类型映射不得有缺失" = !any(is.na(is_anc)))
eff <- rep(0, NG); eff[1:150] <- rnorm(150, 0.9, 0.25)            # 150 个基因带类型效应
mu  <- outer(base, rep(1, length(cols))) * exp(outer(eff, ifelse(is_anc, 1, 0)))
mu  <- mu * matrix(exp(rnorm(NG * length(cols), 0, 0.35)), NG)    # 库间离散
cnt <- matrix(rpois(length(mu), mu), NG, dimnames = list(sprintf("SYN%07d", seq_len(NG)), NULL))
ann <- data.frame(Geneid = rownames(cnt), Chr = "SYNCHR01",
                  Start = seq(1, by = 1000, length.out = NG),
                  End = seq(800, by = 1000, length.out = NG), Strand = "+",
                  Length = 800L, stringsAsFactors = FALSE, check.names = FALSE)
tab <- cbind(ann, as.data.frame(cnt, check.names = FALSE))
colnames(tab)[7:ncol(tab)] <- paste0(cols, ".sorted.bam")
f_counts <- file.path(OUTDIR, "counts_all_leaf_and_root.txt")
# 第一行是 "#" 注释（真实文件同构；_fig_common.R 的读取方用 comment.char="#" 跳过）
writeLines(c(paste0("# ", SYN_TAG, " | featureCounts-style matrix, ", NG, " genes"),
             capture.output(write.table(tab, sep = "\t", row.names = FALSE, quote = FALSE))),
           f_counts, useBytes = TRUE)
cat(sprintf("[synthetic] counts: %d 基因 x %d 库（叶 %d + 根 %d）\n",
            NG, length(cols), length(leaf_ids), length(root_ids)))

## ============================ 8. pa_result.json ============================
## 判定沿用冻结判据: margin = 园内最近异树 - 自身登记树内最远; ±0.01 为决策带。
D <- matrix(NA_real_, 91, 91, dimnames = list(leaf_ids, leaf_ids)); diag(D) <- 0
for (i in seq_len(nrow(pairs))) { D[pairs[i,1], pairs[i,2]] <- d[i]; D[pairs[i,2], pairs[i,1]] <- d[i] }
TRUTH30 <- list(BW_j = c("BL1","BL2","BL3"),  BW_k = c("BL4","BL5","BL6"),
                BW_l = c("BL7","BL8","BL9"),  BW_m = c("BL10","BL11","BL12"),
                BW_n = c("BL13","BL14","BL15"),
                KLS_1 = c("KL1","KL6","KL11"), KLS_2 = c("KL2","KL7","KL12"),
                KLS_3 = c("KL3","KL8","KL13"), KLS_4 = c("KL4","KL9","KL14"),
                KLS_5 = c("KL5","KL10","KL15"))
ids30 <- unlist(TRUTH30, use.names = FALSE); grp30 <- rep(names(TRUTH30), lengths(TRUTH30))
gar30 <- ifelse(startsWith(grp30, "BW"), "Bangwai", "Kunlushan")
mg <- vapply(seq_along(ids30), function(i) {
  s <- ids30[i]; g <- grp30[i]
  min(D[s, ids30[gar30 == gar30[i] & grp30 != g]]) - max(D[s, setdiff(TRUTH30[[g]], s)])
}, numeric(1))
vd <- ifelse(mg > 0.01, "CONSISTENT", ifelse(mg < -0.01, "INCONSISTENT", "UNDECIDED"))
pa <- list(
  `_SYNTHETIC` = TRUE,
  `_note` = paste("Synthetic stand-in for the frozen pre-registration result file.",
                  "verdict_counts are recomputed from the synthetic gtcheck.",
                  "The exhaustive within-garden permutation p is NOT precomputed here,",
                  "so Fig3's cross-check line will print NA for the frozen p by design."),
  prereg_version = "SYNTHETIC", label = SYN_TAG,
  verdict_counts = as.list(c(table(factor(vd, levels = c("CONSISTENT","INCONSISTENT","UNDECIDED","FAIL"))))),
  within_garden_exact_permutation = list(
    list(garden = "邦崴",   n_partitions = 1401400L, exhaustive = TRUE, p = NULL),
    list(garden = "困鹿山", n_partitions = 1401400L, exhaustive = TRUE, p = NULL)))
writeLines(jsonlite::toJSON(pa, auto_unbox = TRUE, pretty = TRUE, null = "null"),
           file.path(OUTDIR, "pa_result.json"))
cat(sprintf("[synthetic] pa_result.json: verdict_counts = %s\n",
            paste(sprintf("%s=%d", names(table(vd)), as.integer(table(vd))), collapse = " ")))

## ============================ 9. 标识文件 ==================================
writeLines(c(SYN_TAG,
  "本目录下所有文件均为【合成算例】，由 scripts/figs/make_synthetic_example.R 以固定种子 20260902 生成。",
  "它们不是实测数据，任何由其得到的图与数字都不得用于科学结论。",
  "_fig_common.R 检测到本标记文件即进入合成模式，会在 stdout 打印醒目提示，",
  "并把输出写到 figs_out_SYNTHETIC/。真实数据的获取方式见 scripts/figs/INPUT_CONTRACT.md 第四节。"),
  file.path(OUTDIR, ".SYNTHETIC_EXAMPLE"))
inv <- sort(list.files(OUTDIR, all.files = TRUE, no.. = TRUE))
writeLines(c(paste0("# ", SYN_TAG), "",
  sprintf("生成脚本: scripts/figs/make_synthetic_example.R  随机种子: 20260902  R: %s", getRversion()),
  "", "| 文件 | 字节 | sha256 |", "|---|---:|---|",
  vapply(inv, function(f) sprintf("| `%s` | %d | `%s` |", f,
         file.size(file.path(OUTDIR, f)),
         if (requireNamespace("digest", quietly = TRUE))
           digest::digest(file.path(OUTDIR, f), algo = "sha256", file = TRUE) else "n/a"),
         character(1))),
  file.path(OUTDIR, "MANIFEST_SYNTHETIC.md"))
cat("[synthetic] 完成。共", length(inv), "个文件。\n")
