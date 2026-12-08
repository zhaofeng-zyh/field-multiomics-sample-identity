# 2026-11-14 完整互换版：REASSIGN 加 KL7→K-田间树4；OUT 改到 75 号目录。其余逐字同原脚本。
#!/usr/bin/env Rscript
# 把「DNA 身份校正」的效应拆成两块,回答:0→39 到底是谁带来的?
#   (a) 91 原标签(含孤儿 BL12、BL3/KL9 用原树号)          —— 已知 FDR<0.05 = 0
#   (b) 90 = 仅剔除孤儿 BL12,树号仍用原始(不做交换修正)   —— 孤儿单独贡献
#   (c) 90 = 剔孤儿 + BL3/KL9 树号交换修正(=v8 主分析)     —— 已知 FDR<0.05 = 39
# 除 meta 外,流程与 a1_v8.R 完全一致(同一函数体照抄),保证只有身份标签在变。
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
  df$田间树<-tr; df$flowcell<-lib$flowcell[match(df$原始样本ID,lib$交付样本名)]
  df$flowcell[is.na(df$flowcell)|df$flowcell==""]<-"无建库信息"; df[!is.na(df$田间树),] }
run <- function(L){ trees<-unique(L$田间树)
  tc<-sapply(trees,function(t) rowSums(mat[,L$原始样本ID[L$田间树==t],drop=FALSE])); colnames(tc)<-trees
  tg<-L$园[match(trees,L$田间树)]; y<-DGEList(counts=tc); keep<-filterByExpr(y)
  y<-y[keep,,keep.lib.sizes=FALSE]; y<-calcNormFactors(y); lc<-cpm(y,log=TRUE,prior.count=2)
  gd<-unique(tg); gm<-sapply(gd,function(g) rowMeans(lc[,tg==g,drop=FALSE])); colnames(gm)<-gd
  list(gm=gm,gardens=gd,ntree=length(trees),ngene=nrow(lc)) }
deg <- function(L){ A<-run(L); ty<-factor(ifelse(A$gardens%in%ANCIENT,"古树","栽培型"),levels=c("栽培型","古树"))
  res<-topTable(eBayes(lmFit(A$gm,model.matrix(~ty))),coef=2,number=Inf,sort.by="none"); list(A=A,res=res) }

leaf91  <- mk(m[is_leafrna & (m$纳排状态=="纳入" | m$原始样本ID==ORPHAN_LEAF), ], reassign=FALSE)  # a
leaf90o <- mk(m[is_leafrna & m$纳排状态=="纳入", ], reassign=FALSE)                                  # b 仅剔孤儿
leaf90c <- mk(m[is_leafrna & m$纳排状态=="纳入", ], reassign=TRUE)                                   # c v8主分析
V <- list(`a) 91原标签(含孤儿)`=leaf91, `b) 90仅剔孤儿BL12`=leaf90o, `c) 90剔孤儿+树号订正(v8主)`=leaf90c)
cat("\n===== 身份校正效应拆解:除标签外流程完全相同 =====\n")
res_list <- list()
for(nm in names(V)){ D<-deg(V[[nm]]); r<-D$res; res_list[[nm]]<-r
  cat(sprintf("%-30s 样本%3d 树%2d 园%d 基因%5d | FDR<0.05=%3d  FDR<0.10=%3d  最小FDR=%.4g  P<0.05=%4d\n",
      nm, nrow(V[[nm]]), D$A$ntree, length(D$A$gardens), D$A$ngene,
      sum(r$adj.P.Val<0.05), sum(r$adj.P.Val<0.10), min(r$adj.P.Val), sum(r$P.Value<0.05))) }
cat("\n--- 两两效应量相关(全基因 logFC) ---\n")
nms<-names(res_list)
for(i in 1:(length(nms)-1)) for(j in (i+1):length(nms)){
  g<-intersect(rownames(res_list[[i]]),rownames(res_list[[j]]))
  cat(sprintf("  %s ↔ %s : r=%.4f (共同基因 %d)\n", substr(nms[i],1,2), substr(nms[j],1,2),
      cor(res_list[[i]][g,"logFC"],res_list[[j]][g,"logFC"]), length(g))) }
saveRDS(res_list, file.path(OUT,"a1_v8_decompose.rds"))
cat("\n拆解结果已存 a1_v8_decompose.rds\n")
