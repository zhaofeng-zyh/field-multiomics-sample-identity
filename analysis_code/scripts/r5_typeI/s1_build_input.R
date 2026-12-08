#!/usr/bin/env Rscript
# R5 校准 · 步骤1：按冻结表构建 90 叶样 counts（不信文件名，按身份表筛）
# 注意：文件名 90leaf 实含 160 样(叶84/根61)
suppressMessages({library(edgeR)})
C <- file.path(Sys.getenv("DATA_DIR", "."), "project/_analysis/58_R5_typeI_calibration_20260916")
F <- file.path(Sys.getenv("DATA_DIR", "."), "analysis/02_transcriptome_zijuan/counts_all_90leaf.txt")
FZ <- file.path(Sys.getenv("DATA_DIR", "."), "project/00_sampling_metadata/冻结映射表_canonical_v7_20260721.csv")
BR <- Sys.glob(file.path(Sys.getenv("DATA_DIR", "."), "sample_ids/03_vendor_delivery_manifests/R2306桥接表*.csv"))[1]

cnt <- read.delim(F, comment.char = "#", check.names = FALSE)
stopifnot(all(c("Geneid","Chr") %in% names(cnt)))
mat <- as.matrix(cnt[, -(1:6)]); rownames(mat) <- cnt$Geneid
colnames(mat) <- sub("\\.sorted\\.bam$", "", basename(colnames(mat)))
cat(sprintf("[代码统计|可信] 原始矩阵 %d 基因 x %d 列\n", nrow(mat), ncol(mat)))

fz <- read.csv(FZ, fileEncoding = "UTF-8-BOM", stringsAsFactors = FALSE)
leaf <- fz[fz$组学 == "转录组" & grepl("纳入", fz$纳排状态) & fz$组织 == "叶", ]
stopifnot(nrow(leaf) == 90)

## 景迈列用 R2306 厂商编码，需桥接表映射回 JL 号
if (!is.na(BR) && file.exists(BR)) {
  br <- read.csv(BR, fileEncoding = "UTF-8-BOM", stringsAsFactors = FALSE)
  cat(sprintf("  桥接表列: %s\n", paste(head(names(br), 6), collapse = ", ")))
  saveRDS(br, file.path(C, "out/bridge_raw.rds"))
}
cat(sprintf("  counts 列中 R2306 编码 %d 个\n", sum(grepl("^R2306", colnames(mat)))))
cat(sprintf("  冻结表纳入叶样 %d 个；其中景迈 %d\n", nrow(leaf), sum(leaf$园 == "景迈")))
saveRDS(list(mat = mat, leaf = leaf), file.path(C, "out/step1_raw.rds"))
