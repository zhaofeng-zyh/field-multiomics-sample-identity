# 2026-11-14 完整互换版：REASSIGN 加 KL7→K-田间树4；OUT 改到 75 号目录。其余逐字同原脚本。
#!/usr/bin/env Rscript
# ============================================================================
# 模型不确定性：那 39 个命中换一种统计模型还在不在？
#   logCPM(prior.count=2) → lmFit → eBayes，缺 voom / trend / QLF / DESeq2 / 层级模型。
# 本脚本【固定其余维度为 v8 主分析口径】(filterByExpr 不带 group + TMM + 树→园)，
# 只变检验方法，在三个标签版本上各跑一遍 —— 直接回答"39 是否依赖建模选择"。
#
# 五种方法(都在同一固定基因集、同一聚合层级上)：
#   M1 limma            园均值 logCPM → lmFit → eBayes            (= v8 主分析)
#   M2 limma-trend      同上但 eBayes(trend=TRUE)
#   M3 limma-voom       树级计数 → voom(以园为设计) → lmFit → eBayes
#   M4 edgeR-QLF        园级汇总计数 → glmQLFit → glmQLFTest
#   M5 DESeq2           园级汇总计数 → DESeq(Wald)
#   M6 园级穷举精确置换  choose(6,3)=20，p 下限 0.10（作为参照上限）
# 注：M4/M5 需整数计数，故用园级汇总计数；M1/M2 用园均值 logCPM；M3 用树级。
#     三者的"观测单位"不同，这本身也是模型不确定性的一部分，结果须分别标注。
# ============================================================================
suppressMessages({library(edgeR); library(limma); library(DESeq2)})
set.seed(20260725)
OUT <- file.path(Sys.getenv("DATA_DIR", "."), "project/_analysis/75_A1_series_full_swap_20261114/out")
ANCIENT <- c("困鹿山","景迈","邦崴")
FT_V4 <- file.path(Sys.getenv("DATA_DIR", "."), "metadata/冻结映射表_canonical_v4_20260718.csv")
REASSIGN <- c(BL3="B-田间树2", KL9="K-田间树2", KL7="K-田间树4"); ORPHAN <- "BL12"

cnt <- read.delim(file.path(Sys.getenv("DATA_DIR", "."), "analysis/02_transcriptome_zijuan/counts_all_90leaf.txt"), comment.char="#", check.names=FALSE)
rownames(cnt) <- cnt$Geneid
mat <- as.matrix(cnt[,-(1:6)]); colnames(mat) <- sub("\\.sorted\\.bam$","",basename(colnames(mat)))
brg <- read.csv(file.path(Sys.getenv("DATA_DIR", "."), "sample_ids/03_vendor_delivery_manifests/R2306桥接表_由MyPassport文件夹名解出_20260716.csv"),
                stringsAsFactors=FALSE, fileEncoding="UTF-8")
r2m <- setNames(brg$原始采样编号, brg$华大交付名)
colnames(mat) <- ifelse(colnames(mat) %in% names(r2m), r2m[colnames(mat)], colnames(mat))
m  <- read.csv(FT_V4, fileEncoding="UTF-8-BOM", stringsAsFactors=FALSE)
ft <- readRDS(file.path(Sys.getenv("DATA_DIR", "."), "analysis/chain_audit/field_tree.rds"))
fmap <- setNames(ft$field$田间树, ft$field$采样号)
L0 <- m[m$组学=="转录组" & m$组织=="叶" & m$原始样本ID %in% colnames(mat), ]
L0$田间树 <- fmap[L0$原始样本ID]; L0 <- L0[!is.na(L0$田间树),]

mk <- function(v){ L <- L0
  if(v!="v91_原标签") L <- L[L$原始样本ID != ORPHAN,]
  if(v=="v90_剔孤儿+树号订正") for(s in names(REASSIGN)) if(s %in% L$原始样本ID) L$田间树[L$原始样本ID==s] <- REASSIGN[s]
  data.frame(sample=L$原始样本ID, garden=L$园, tree=L$田间树, stringsAsFactors=FALSE) }
type_of <- function(g) factor(ifelse(g %in% ANCIENT,"古树","栽培型"), levels=c("栽培型","古树"))

tree_counts <- function(md){
  trees <- unique(md$tree)
  tc <- sapply(trees, function(t) rowSums(mat[, md$sample[md$tree==t], drop=FALSE])); colnames(tc) <- trees
  list(counts=tc, garden=md$garden[match(trees, md$tree)]) }

run_all <- function(v){
  md <- mk(v); x <- tree_counts(md); ty_tree <- type_of(x$garden)
  y0 <- DGEList(x$counts); keep <- suppressWarnings(filterByExpr(y0))   # v8 口径:不带 group
  tc <- x$counts[keep,,drop=FALSE]; ng <- sum(keep)
  gs <- unique(x$garden); tt <- type_of(gs); des <- model.matrix(~tt)
  # 园级汇总计数(供 QLF / DESeq2)
  gc <- sapply(gs, function(g) rowSums(tc[, x$garden==g, drop=FALSE])); colnames(gc) <- gs
  # 园均值 logCPM(供 limma / limma-trend)
  y <- suppressMessages(calcNormFactors(DGEList(tc)))
  lc <- cpm(y, log=TRUE, prior.count=2)
  gm <- sapply(gs, function(g) rowMeans(lc[, x$garden==g, drop=FALSE])); colnames(gm) <- gs
  hit <- function(q) sum(q < 0.05, na.rm=TRUE)
  r <- c()
  r["M1_limma"]      <- hit(topTable(eBayes(lmFit(gm, des)), coef=2, number=Inf, sort.by="none")$adj.P.Val)
  r["M2_limmaTrend"] <- hit(topTable(eBayes(lmFit(gm, des), trend=TRUE), coef=2, number=Inf, sort.by="none")$adj.P.Val)
  dt <- model.matrix(~ty_tree)
  yv <- suppressMessages(calcNormFactors(DGEList(tc)))
  r["M3_limmaVoom"]  <- hit(topTable(eBayes(lmFit(voom(yv, dt), dt)), coef=2, number=Inf, sort.by="none")$adj.P.Val)
  yq <- suppressMessages(calcNormFactors(DGEList(gc)))
  yq <- estimateDisp(yq, des)
  r["M4_edgeR_QLF"]  <- hit(topTags(glmQLFTest(glmQLFit(yq, des), coef=2), n=Inf, sort.by="none")$table$FDR)
  dds <- DESeqDataSetFromMatrix(round(gc), data.frame(tt=tt, row.names=gs), ~tt)
  dds <- suppressMessages(DESeq(dds, quiet=TRUE))
  r["M5_DESeq2"]     <- hit(as.data.frame(results(dds))$padj)
  # M6 精确置换
  obs <- gs %in% ANCIENT; AS <- combn(seq_along(gs), sum(obs))
  lfc <- rowMeans(gm[,obs,drop=FALSE]) - rowMeans(gm[,!obs,drop=FALSE])
  ps <- vapply(seq_len(ncol(AS)), function(j){ ing <- seq_along(gs) %in% AS[,j]
    rowMeans(gm[,ing,drop=FALSE]) - rowMeans(gm[,!ing,drop=FALSE]) }, numeric(nrow(gm)))
  r["M6_exactPerm"]  <- hit(p.adjust(rowMeans(abs(ps) >= abs(lfc)-1e-12), "BH"))
  c(基因数=ng, r) }

VERS <- c("v91_原标签","v90_仅剔孤儿","v90_剔孤儿+树号订正")
R <- t(sapply(VERS, run_all))
cat("=== 固定 v8 口径(filterByExpr 不带 group + TMM + 树→园),只变检验方法 ===\n")
cat("=== 各方法的 FDR<0.05 命中数 ===\n"); print(R)
cat("\n读数:\n")
mm <- R[, setdiff(colnames(R), "基因数"), drop=FALSE]
cat(sprintf("  订正后标签在 %d 种方法中的命中范围: %d – %d(中位 %.0f)\n",
            ncol(mm), min(mm[3,]), max(mm[3,]), median(mm[3,])))
cat(sprintf("  给 0 命中的方法数(订正后标签): %d / %d\n", sum(mm[3,]==0), ncol(mm)))
cat(sprintf("  v8 主分析(M1_limma)给 %d;若换成其它方法,结果为: %s\n", mm[3,"M1_limma"],
            paste(sprintf("%s=%d", setdiff(colnames(mm),"M1_limma"), mm[3, setdiff(colnames(mm),"M1_limma")]), collapse=", ")))
saveRDS(list(hits=R, spec="filterByExpr(no group) + TMM + 树→园"), file.path(OUT,"a1_model_uncertainty.rds"))
cat("\n完成。产物 a1_model_uncertainty.rds\n")
