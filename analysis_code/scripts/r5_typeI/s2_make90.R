#!/usr/bin/env Rscript
# R5 校准 · 步骤2：构建 90 叶样矩阵（两种命名混用，需双路映射）
# 实测：景迈 16 个叶样中 9 个以 JL* 原名在 counts，7 个用 R2306 厂商编码，须经桥接表
suppressMessages({library(edgeR)})
C <- file.path(Sys.getenv("DATA_DIR", "."), "project/_analysis/58_R5_typeI_calibration_20260916")
d <- readRDS(file.path(C,"out/step1_raw.rds")); br <- readRDS(file.path(C,"out/bridge_raw.rds"))
mat <- d$mat; leaf <- d$leaf
cn <- colnames(mat)
brl <- br[br$组织 == "叶", ]
map <- setNames(brl$原始采样编号, brl$华大交付名)   # R2306xxx -> JLn
newname <- ifelse(cn %in% names(map), unname(map[cn]), cn)
colnames(mat) <- newname
keep <- leaf$原始样本ID
stopifnot(all(keep %in% colnames(mat)))             # 90 个必须全部可达
M <- mat[, keep, drop = FALSE]
stopifnot(ncol(M) == 90, !anyDuplicated(colnames(M)))
meta <- data.frame(sample = keep,
                   garden = leaf$园[match(keep, leaf$原始样本ID)],
                   type   = leaf$类型[match(keep, leaf$原始样本ID)],
                   tree   = leaf$canonical树ID[match(keep, leaf$原始样本ID)],
                   stringsAsFactors = FALSE)
GM <- c("邦崴"="Bangwai","困鹿山"="Kunlushan","景迈"="Jingmai",
        "祖祥"="Zuxiang","牛洛河"="Niuluohe","茶博园"="Chabo")
meta$garden_en <- unname(GM[meta$garden]); stopifnot(!any(is.na(meta$garden_en)))
meta$grp <- ifelse(meta$type == "古树", "AT", "PT")
cat(sprintf("[代码统计|可信] 矩阵 %d 基因 x %d 样\n", nrow(M), ncol(M)))
print(table(meta$garden_en, meta$grp))
cat(sprintf("  唯一树 %d\n", length(unique(meta$tree))))
saveRDS(list(M = M, meta = meta), file.path(C, "out/step2_mat90.rds"))
