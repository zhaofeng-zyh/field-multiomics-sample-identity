# 2026-11-14 完整互换版：REASSIGN 加 KL7→K-田间树4；OUT 改到 75 号目录。其余逐字同原脚本。
#!/usr/bin/env Rscript
# 身份错标的敏感性曲线:从 v8 校正后的 90 叶出发,随机把 k 个样本改挂到"同园内的另一棵树"
# (模仿 BL3/KL9 这类园内相邻树错挂),重跑同一流程,记录 FDR<0.05 命中数。
# 双重用途:①方法学论文的核心图(错标率→信号存活) ②对我们自己 39 个候选的诚实压力测试。
suppressMessages({library(edgeR); library(limma)})
set.seed(20260725)
OUT <- file.path(Sys.getenv("DATA_DIR", "."), "project/_analysis/75_A1_series_full_swap_20261114/out")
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
lib <- read.csv(file.path(Sys.getenv("DATA_DIR", "."), "sample_ids/03_vendor_delivery_manifests/华大转录组_建库上机链路_从raw_data结构提取_20260715.csv"), stringsAsFactors=FALSE, fileEncoding="UTF-8")
is_leafrna <- m$组学=="转录组" & m$组织=="叶" & m$原始样本ID %in% colnames(mat)
base <- m[is_leafrna & m$纳排状态=="纳入", ]
tr <- field_map[base$原始样本ID]
for(s in names(REASSIGN)) if(s %in% base$原始样本ID) tr[base$原始样本ID==s] <- REASSIGN[s]
base$田间树 <- tr; base <- base[!is.na(base$田间树),]

hits <- function(L){ trees<-unique(L$田间树)
  tc<-sapply(trees,function(t) rowSums(mat[,L$原始样本ID[L$田间树==t],drop=FALSE])); colnames(tc)<-trees
  tg<-L$园[match(trees,L$田间树)]; y<-DGEList(counts=tc); keep<-suppressWarnings(filterByExpr(y))
  y<-y[keep,,keep.lib.sizes=FALSE]; y<-suppressMessages(calcNormFactors(y)); lc<-cpm(y,log=TRUE,prior.count=2)
  gd<-unique(tg); gm<-sapply(gd,function(g) rowMeans(lc[,tg==g,drop=FALSE])); colnames(gm)<-gd
  ty<-factor(ifelse(gd%in%ANCIENT,"古树","栽培型"),levels=c("栽培型","古树"))
  r<-topTable(eBayes(lmFit(gm,model.matrix(~ty))),coef=2,number=Inf,sort.by="none")
  c(fdr05=sum(r$adj.P.Val<0.05), fdr10=sum(r$adj.P.Val<0.10)) }

REPS <- 30; KS <- c(1,2,3,5,8)
cat(sprintf("基线(k=0,v8校正后 90 叶): FDR<0.05=%d FDR<0.10=%d\n", hits(base)["fdr05"], hits(base)["fdr10"]))
out <- list()
for(k in KS){ v<-matrix(NA,REPS,2,dimnames=list(NULL,c("fdr05","fdr10")))
  for(i in 1:REPS){ L<-base
    idx<-sample(nrow(L),k)
    for(j in idx){ g<-L$园[j]; cand<-setdiff(unique(L$田间树[L$园==g]), L$田间树[j])
      if(length(cand)) L$田间树[j]<-sample(cand,1) }
    v[i,]<-hits(L) }
  out[[as.character(k)]]<-v
  cat(sprintf("k=%d 错标: FDR<0.05 中位=%.0f  四分位[%.0f,%.0f]  归零比例=%.0f%%  |  FDR<0.10 中位=%.0f\n",
      k, median(v[,"fdr05"]), quantile(v[,"fdr05"],.25), quantile(v[,"fdr05"],.75),
      100*mean(v[,"fdr05"]==0), median(v[,"fdr10"]))) }
saveRDS(out, file.path(OUT,"a1_v8_mislabel_sim.rds"))
cat("\n模拟结果已存 a1_v8_mislabel_sim.rds\n")
