# 2026-11-14 完整互换版：REASSIGN 加 KL7→K-田间树4；OUT 改到 75 号目录。其余逐字同原脚本。
# 核实:39 个命中是否依赖 filterByExpr 的口径选择(不带 group vs 带 group)
suppressMessages({library(edgeR); library(limma)})
ANCIENT <- c("困鹿山","景迈","邦崴")
FT_V4 <- file.path(Sys.getenv("DATA_DIR", "."), "metadata/冻结映射表_canonical_v4_20260718.csv")
REASSIGN <- c(BL3="B-田间树2", KL9="K-田间树2", KL7="K-田间树4")
cnt <- read.delim(file.path(Sys.getenv("DATA_DIR", "."), "analysis/02_transcriptome_zijuan/counts_all_90leaf.txt"), comment.char="#", check.names=FALSE)
rownames(cnt) <- cnt$Geneid
mat <- as.matrix(cnt[,-(1:6)]); colnames(mat) <- sub("\\.sorted\\.bam$","",basename(colnames(mat)))
brg <- read.csv(file.path(Sys.getenv("DATA_DIR", "."), "sample_ids/03_vendor_delivery_manifests/R2306桥接表_由MyPassport文件夹名解出_20260716.csv"), stringsAsFactors=FALSE, fileEncoding="UTF-8")
r2m <- setNames(brg$原始采样编号, brg$华大交付名); colnames(mat) <- ifelse(colnames(mat)%in%names(r2m), r2m[colnames(mat)], colnames(mat))
m  <- read.csv(FT_V4, fileEncoding="UTF-8-BOM", stringsAsFactors=FALSE)
ft <- readRDS(file.path(Sys.getenv("DATA_DIR", "."), "analysis/chain_audit/field_tree.rds"))
field_map <- setNames(ft$field$田间树, ft$field$采样号)
L <- m[m$组学=="转录组" & m$组织=="叶" & m$原始样本ID %in% colnames(mat) & m$纳排状态=="纳入", ]
tr <- field_map[L$原始样本ID]; for(s in names(REASSIGN)) if(s %in% L$原始样本ID) tr[L$原始样本ID==s]<-REASSIGN[s]
L$田间树 <- tr; L <- L[!is.na(L$田间树),]
SUB <- mat[, L$原始样本ID, drop=FALSE]
trees <- unique(L$田间树)
tc <- sapply(trees, function(t) rowSums(SUB[, L$原始样本ID[L$田间树==t], drop=FALSE])); colnames(tc)<-trees
tg <- L$园[match(trees, L$田间树)]
ty <- factor(ifelse(tg %in% ANCIENT,"古树","栽培型"), levels=c("栽培型","古树"))

run <- function(keep, lab){
  y <- DGEList(tc[keep,,drop=FALSE]); y <- suppressMessages(calcNormFactors(y))
  lc <- cpm(y, log=TRUE, prior.count=2)
  gd <- unique(tg); gm <- sapply(gd, function(g) rowMeans(lc[,tg==g,drop=FALSE])); colnames(gm)<-gd
  tt <- factor(ifelse(gd %in% ANCIENT,"古树","栽培型"), levels=c("栽培型","古树"))
  r <- topTable(eBayes(lmFit(gm, model.matrix(~tt))), coef=2, number=Inf, sort.by="none")
  cat(sprintf("%-42s 基因 %5d  FDR<0.05 = %3d  FDR<0.10 = %4d  最小FDR %.4f\n",
      lab, sum(keep), sum(r$adj.P.Val<0.05), sum(r$adj.P.Val<0.10), min(r$adj.P.Val)))
  invisible(rownames(tc)[keep][r$adj.P.Val<0.05])
}
y0 <- DGEList(tc)
k_nogroup <- suppressWarnings(filterByExpr(y0))
k_group   <- suppressWarnings(filterByExpr(y0, group=ty))
cat("=== 同一份数据、同一套下游流程,只改 filterByExpr 口径 ===\n")
g1 <- run(k_nogroup, "A) filterByExpr(y) 不带 group [=v8口径]")
g2 <- run(k_group,   "B) filterByExpr(y, group=类型) [=备选方案]")
cat(sprintf("\n两套基因集:A %d 个, B %d 个, 交集 %d 个\n",
    sum(k_nogroup), sum(k_group), sum(k_nogroup & k_group)))
cat(sprintf("A 的 39 个命中里,有 %d 个也在 B 的基因集内\n", sum(g1 %in% rownames(tc)[k_group])))
