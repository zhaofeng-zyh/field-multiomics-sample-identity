# 2026-11-14 完整互换版：REASSIGN 加 KL7→K-田间树4；OUT 改到 75 号目录。其余逐字同原脚本。
#!/usr/bin/env Rscript
# ============================================================================
# 零模型 I 型错误校准：6 个园的设计下，哪种检验方法是可信的？
# 起因：§4.8 发现同一份园级汇总计数上 edgeR-QLF 给 0、DESeq2 给 1,722。
#       仅凭"命中多少"无法判断谁对——必须看【无真实效应时各方法报出多少】。
# 做法：穷举 choose(6,3)=20 种"三园 vs 三园"分配。真实的古树/栽培型分配及其互补
#       共 2 种作为"观测"；其余 18 种在生物学上没有理由存在真实的类型效应，
#       可作为【经验零分布】——一个校准良好的方法在这 18 种下应极少报出命中。
# 注意其局限（须与结果并列写出）：这 18 种分配并非严格的"无效应"真值——
#       园与园之间本就存在真实差异（地点、土壤、品种背景），任意三园对三园
#       都可能捕捉到真实的园间结构。因此本校准给出的是【上界意义的经验 I 型错误】：
#       某方法在此都报出大量命中，说明它在该设计下不可信；反之不能反证它可信。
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
r2m <- setNames(brg$原始采样编号, brg$华大交付名); colnames(mat) <- ifelse(colnames(mat)%in%names(r2m), r2m[colnames(mat)], colnames(mat))
m  <- read.csv(FT_V4, fileEncoding="UTF-8-BOM", stringsAsFactors=FALSE)
ft <- readRDS(file.path(Sys.getenv("DATA_DIR", "."), "analysis/chain_audit/field_tree.rds"))
fmap <- setNames(ft$field$田间树, ft$field$采样号)
L <- m[m$组学=="转录组" & m$组织=="叶" & m$原始样本ID %in% colnames(mat) & m$纳排状态=="纳入", ]
L$田间树 <- fmap[L$原始样本ID]; L <- L[!is.na(L$田间树),]
for(s in names(REASSIGN)) if(s %in% L$原始样本ID) L$田间树[L$原始样本ID==s] <- REASSIGN[s]
stopifnot("应为 90 个叶样本" = nrow(L)==90)

trees <- unique(L$田间树)
tc0 <- sapply(trees, function(t) rowSums(mat[, L$原始样本ID[L$田间树==t], drop=FALSE])); colnames(tc0) <- trees
tg <- L$园[match(trees, L$田间树)]
keep <- suppressWarnings(filterByExpr(DGEList(tc0)))      # v8 口径
tc <- tc0[keep,,drop=FALSE]
gs <- unique(tg)
gc <- sapply(gs, function(g) rowSums(tc[, tg==g, drop=FALSE])); colnames(gc) <- gs
y  <- suppressMessages(calcNormFactors(DGEList(tc)))
lc <- cpm(y, log=TRUE, prior.count=2)
gm <- sapply(gs, function(g) rowMeans(lc[, tg==g, drop=FALSE])); colnames(gm) <- gs
cat(sprintf("固定基因集 %d;园 %s\n", nrow(tc), paste(gs, collapse=" ")))

AS <- combn(length(gs), 3)
obs_true <- which(apply(AS, 2, function(j) setequal(gs[j], ANCIENT)))
obs_comp <- which(apply(AS, 2, function(j) setequal(setdiff(gs, gs[j]), ANCIENT)))
cat(sprintf("穷举 %d 种分配;真实分配 #%d,其互补 #%d\n", ncol(AS), obs_true, obs_comp))

hits <- function(j){
  ing <- seq_along(gs) %in% AS[,j]
  grp <- factor(ifelse(ing, "A", "B"), levels=c("B","A")); des <- model.matrix(~grp)
  h <- c()
  h["limma"]      <- sum(topTable(eBayes(lmFit(gm, des)), coef=2, number=Inf, sort.by="none")$adj.P.Val < 0.05)
  h["limmaTrend"] <- sum(topTable(eBayes(lmFit(gm, des), trend=TRUE), coef=2, number=Inf, sort.by="none")$adj.P.Val < 0.05)
  yq <- suppressMessages(calcNormFactors(DGEList(gc))); yq <- estimateDisp(yq, des)
  h["edgeR_QLF"]  <- sum(topTags(glmQLFTest(glmQLFit(yq, des), coef=2), n=Inf, sort.by="none")$table$FDR < 0.05)
  dds <- DESeqDataSetFromMatrix(round(gc), data.frame(grp=grp, row.names=gs), ~grp)
  dds <- suppressMessages(DESeq(dds, quiet=TRUE))
  h["DESeq2"]     <- sum(as.data.frame(results(dds))$padj < 0.05, na.rm=TRUE)
  h }

R <- t(sapply(seq_len(ncol(AS)), hits))
rownames(R) <- sapply(seq_len(ncol(AS)), function(j) paste(gs[AS[,j]], collapse="+"))
isobs <- seq_len(ncol(AS)) %in% c(obs_true, obs_comp)
cat("\n=== 各方法在 20 种三园分配下的 FDR<0.05 命中数 ===\n")
cat(sprintf("%-24s %10s %12s %11s %9s\n", "分配(前三园)", "limma", "limmaTrend", "edgeR_QLF", "DESeq2"))
for(i in order(-R[,"limma"])) cat(sprintf("%-24s %10d %12d %11d %9d%s\n",
    rownames(R)[i], R[i,"limma"], R[i,"limmaTrend"], R[i,"edgeR_QLF"], R[i,"DESeq2"],
    ifelse(isobs[i], "   ← 真实古树/栽培型分配", "")))
cat("\n=== 经验零分布(18 种非观测分配) ===\n")
NL <- R[!isobs,,drop=FALSE]
for(mth in colnames(R)) cat(sprintf("  %-11s 中位 %7.0f  最大 %7.0f  报出>0 的分配数 %2d/18  |  观测分配 %d\n",
    mth, median(NL[,mth]), max(NL[,mth]), sum(NL[,mth]>0), R[obs_true,mth]))
cat("\n判读:某方法若在 18 种非观测分配下也普遍报出大量命中,说明它在 6 园设计下不可信。\n")
saveRDS(list(hits=R, is_observed=isobs, obs_idx=c(obs_true,obs_comp)), file.path(OUT,"a1_null_calibration.rds"))
cat("完成。产物 a1_null_calibration.rds\n")
