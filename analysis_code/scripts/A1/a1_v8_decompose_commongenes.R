# 2026-11-14 完整互换版：REASSIGN 加 KL7→K-田间树4；OUT 改到 75 号目录。其余逐字同原脚本。
#!/usr/bin/env Rscript
# 补强:三版身份标签的比较,改用「统一基因集」重跑,排除 filterByExpr 因树组成不同而筛出不同基因集
# 所带来的不公平比较(原 decompose 三版基因数 24433/24413/24383)。
# 做法:①先各自跑 filterByExpr 得三套基因集,取交集 ②用交集基因重算 logCPM→园均值→limma
#      ③另给一版"以校正态基因集为准"的敏感性,看结论是否依赖基因集选择。
suppressMessages({library(edgeR); library(limma)})
OUT <- file.path(Sys.getenv("DATA_DIR", "."), "project/_analysis/75_A1_series_full_swap_20261114/out")
ANCIENT <- c("困鹿山","景迈","邦崴")
FT_V4 <- file.path(Sys.getenv("DATA_DIR", "."), "metadata/冻结映射表_canonical_v4_20260718.csv")
REASSIGN <- c(BL3="B-田间树2", KL9="K-田间树2", KL7="K-田间树4"); ORPHAN_LEAF <- "BL12"
cnt <- read.delim(file.path(Sys.getenv("DATA_DIR", "."), "analysis/02_transcriptome_zijuan/counts_all_90leaf.txt"), comment.char="#", check.names=FALSE)
rownames(cnt) <- cnt$Geneid
mat <- as.matrix(cnt[,-(1:6)]); colnames(mat) <- sub("\\.sorted\\.bam$","",basename(colnames(mat)))
brg <- read.csv(file.path(Sys.getenv("DATA_DIR", "."), "sample_ids/03_vendor_delivery_manifests/R2306桥接表_由MyPassport文件夹名解出_20260716.csv"), stringsAsFactors=FALSE, fileEncoding="UTF-8")
r2m <- setNames(brg$原始采样编号, brg$华大交付名); colnames(mat) <- ifelse(colnames(mat)%in%names(r2m), r2m[colnames(mat)], colnames(mat))
m  <- read.csv(FT_V4, fileEncoding="UTF-8-BOM", stringsAsFactors=FALSE)
ft <- readRDS(file.path(Sys.getenv("DATA_DIR", "."), "analysis/chain_audit/field_tree.rds"))
field_map <- setNames(ft$field$田间树, ft$field$采样号)
lib <- read.csv(file.path(Sys.getenv("DATA_DIR", "."), "sample_ids/03_vendor_delivery_manifests/华大转录组_建库上机链路_从raw_data结构提取_20260715.csv"), stringsAsFactors=FALSE, fileEncoding="UTF-8")
is_leafrna <- m$组学=="转录组" & m$组织=="叶" & m$原始样本ID %in% colnames(mat)
mk <- function(df, reassign=FALSE){ tr<-field_map[df$原始样本ID]
  if(reassign) for(s in names(REASSIGN)) if(s %in% df$原始样本ID) tr[df$原始样本ID==s]<-REASSIGN[s]
  df$田间树<-tr; df[!is.na(df$田间树),] }
V <- list(
  `a) 91原标签(含孤儿)`      = mk(m[is_leafrna & (m$纳排状态=="纳入" | m$原始样本ID==ORPHAN_LEAF), ], FALSE),
  `b) 90仅剔孤儿BL12`        = mk(m[is_leafrna & m$纳排状态=="纳入", ], FALSE),
  `c) 90剔孤儿+树号订正(v8主)`= mk(m[is_leafrna & m$纳排状态=="纳入", ], TRUE))

tree_counts <- function(L){ trees<-unique(L$田间树)
  tc<-sapply(trees,function(t) rowSums(mat[,L$原始样本ID[L$田间树==t],drop=FALSE])); colnames(tc)<-trees
  list(tc=tc, garden=L$园[match(trees,L$田间树)]) }
keepset <- function(L){ X<-tree_counts(L); y<-DGEList(counts=X$tc)
  rownames(X$tc)[suppressWarnings(filterByExpr(y))] }
test_on <- function(L, genes){ X<-tree_counts(L)
  y<-DGEList(counts=X$tc[genes,,drop=FALSE]); y<-suppressMessages(calcNormFactors(y))
  lc<-cpm(y,log=TRUE,prior.count=2)
  gd<-unique(X$garden); gm<-sapply(gd,function(g) rowMeans(lc[,X$garden==g,drop=FALSE])); colnames(gm)<-gd
  ty<-factor(ifelse(gd%in%ANCIENT,"古树","栽培型"),levels=c("栽培型","古树"))
  topTable(eBayes(lmFit(gm,model.matrix(~ty))),coef=2,number=Inf,sort.by="none") }

ks <- lapply(V, keepset)
cat("各版 filterByExpr 保留基因数:", sapply(ks,length), "\n")
common <- Reduce(intersect, ks); cat("三版交集基因数:", length(common), "\n\n")
cat("===== 口径1:统一用【三版交集基因集】=====\n")
r_common <- lapply(V, test_on, genes=common)
for(nm in names(r_common)) cat(sprintf("%-30s FDR<0.05=%3d  FDR<0.10=%3d  最小FDR=%.4g\n", nm,
    sum(r_common[[nm]]$adj.P.Val<0.05), sum(r_common[[nm]]$adj.P.Val<0.10), min(r_common[[nm]]$adj.P.Val)))
cat("\n===== 口径2:统一用【校正态(c)的基因集】=====\n")
r_cset <- lapply(V, test_on, genes=ks[[3]])
for(nm in names(r_cset)) cat(sprintf("%-30s FDR<0.05=%3d  FDR<0.10=%3d  最小FDR=%.4g\n", nm,
    sum(r_cset[[nm]]$adj.P.Val<0.05), sum(r_cset[[nm]]$adj.P.Val<0.10), min(r_cset[[nm]]$adj.P.Val)))
cat("\n===== 口径3:统一用【原标签态(a)的基因集】=====\n")
r_aset <- lapply(V, test_on, genes=ks[[1]])
for(nm in names(r_aset)) cat(sprintf("%-30s FDR<0.05=%3d  FDR<0.10=%3d  最小FDR=%.4g\n", nm,
    sum(r_aset[[nm]]$adj.P.Val<0.05), sum(r_aset[[nm]]$adj.P.Val<0.10), min(r_aset[[nm]]$adj.P.Val)))
saveRDS(list(common=r_common, cset=r_cset, aset=r_aset, keepsets=ks),
        file.path(OUT,"a1_v8_decompose_commongenes.rds"))
cat("\n结论:若三种基因集口径下 a/b 仍为 0、c 仍显著多于 0,则「差异由标签而非基因集筛选带来」成立。\n")
