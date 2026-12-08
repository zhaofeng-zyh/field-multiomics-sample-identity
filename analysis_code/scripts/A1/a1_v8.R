# 2026-11-14 完整互换版：REASSIGN 加 KL7→K-田间树4；OUT 改到 75 号目录。其余逐字同原脚本。
#!/usr/bin/env Rscript
# 【证据等级说明 2026-08-25】本脚本涉及的身份判定依据为 RNA-SNP 指纹（证据等级 L4/L3），
# 非独立 DNA 验证。原注释中的「DNA 校正/仲裁」措辞不准确，已统一更正为「指纹校正/判定」。
# ============================================================================
#  主分析 =【指纹校正叶集 90】：排除孤儿 BL12(g6)；BL3 交换修正→邦崴树2、KL9→困鹿山树2（叶）。
#  敏感性 =【91 原采样标签】（全部保留、原树号），并列报告，主/敏并列不覆盖。
#  取代：v6(88 简单删3叶)、v7(88/91) —— 88 是权宜；90 才是按指纹校正的原则版。
#  读冻结表 v4（9 异常已按 指纹判定落纳排+树号）。边界同前：园=独立单位(古树3 vs 栽培型3)，
#  园级置换最小可达 P=0.10（总体推断以此为界，不称 0.05 显著）；FDR 命中=模型探索性候选，非确认 DEG；
#  混杂(园址/品种/树龄/管理共变)不单独归因树龄。指纹交换修正/孤儿剔除须在论文披露。
# ============================================================================
suppressMessages({library(edgeR); library(limma)})
OUT <- file.path(Sys.getenv("DATA_DIR", "."), "project/_analysis/75_A1_series_full_swap_20261114/out")
ANCIENT <- c("困鹿山","景迈","邦崴")
FT_V4 <- file.path(Sys.getenv("DATA_DIR", "."), "metadata/冻结映射表_canonical_v4_20260718.csv")
REASSIGN <- c(BL3="B-田间树2", KL9="K-田间树2", KL7="K-田间树4")   # 指纹交换修正(叶)：覆盖 field_map
ORPHAN_LEAF <- "BL12"                             # 孤儿叶排除
inputs <- c(counts=file.path(Sys.getenv("DATA_DIR", "."), "analysis/02_transcriptome_zijuan/counts_all_90leaf.txt"), frozen=FT_V4,
            bridge=file.path(Sys.getenv("DATA_DIR", "."), "sample_ids/03_vendor_delivery_manifests/R2306桥接表_由MyPassport文件夹名解出_20260716.csv"))
cat("=== 输入 md5 ===\n"); for(k in names(inputs)) cat(sprintf("  %-7s %s\n", k, tools::md5sum(inputs[k])))

cnt <- read.delim(inputs["counts"], comment.char="#", check.names=FALSE); rownames(cnt) <- cnt$Geneid
mat <- as.matrix(cnt[,-(1:6)]); colnames(mat) <- sub("\\.sorted\\.bam$","",basename(colnames(mat)))
brg <- read.csv(inputs["bridge"], stringsAsFactors=FALSE, fileEncoding="UTF-8")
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
# 主：指纹校正 90（v4 纳入叶=已含 BL3/KL9、已排 BL12；再对 BL3/KL9 覆盖树号）
leaf90 <- mk(m[is_leafrna & m$纳排状态=="纳入", ], reassign=TRUE)
# 敏感性：91 原标签（把 BL12 加回，且 BL3/KL9 用原 field_map、不交换）
leaf91 <- mk(m[is_leafrna & (m$纳排状态=="纳入" | m$原始样本ID==ORPHAN_LEAF), ], reassign=FALSE)
cat(sprintf("\n主(指纹校正)=%d 叶 | 敏感(91原标签)=%d 叶 | 校正: 排孤儿 %s；交换修正 %s\n",
    nrow(leaf90), nrow(leaf91), ORPHAN_LEAF, paste(names(REASSIGN),collapse="/")))

run <- function(L){ trees<-unique(L$田间树)
  tc<-sapply(trees,function(t) rowSums(mat[,L$原始样本ID[L$田间树==t],drop=FALSE])); colnames(tc)<-trees
  tg<-L$园[match(trees,L$田间树)]; y<-DGEList(counts=tc); keep<-filterByExpr(y)  # 标签无关(单组prevalence,既定口径)
  y<-y[keep,,keep.lib.sizes=FALSE]; y<-calcNormFactors(y); lc<-cpm(y,log=TRUE,prior.count=2)
  gd<-unique(tg); gm<-sapply(gd,function(g) rowMeans(lc[,tg==g,drop=FALSE])); colnames(gm)<-gd
  list(gm=gm,gardens=gd,ntree=length(trees),ngene=nrow(lc)) }
fc_of <- function(gm,gd,anc){ ty<-factor(ifelse(gd%in%anc,"古树","栽培型"),levels=c("栽培型","古树"))
  rowMeans(gm[,ty=="古树",drop=FALSE])-rowMeans(gm[,ty=="栽培型",drop=FALSE]) }
deg <- function(L){ A<-run(L); ty<-factor(ifelse(A$gardens%in%ANCIENT,"古树","栽培型"),levels=c("栽培型","古树"))
  res<-topTable(eBayes(lmFit(A$gm,model.matrix(~ty))),coef=2,number=Inf,sort.by="none"); list(A=A,res=res) }

D90<-deg(leaf90); D91<-deg(leaf91)
rep1<-function(tag,D){ r<-D$res; cat(sprintf("[%s] 树%d 园%d 基因%d | |log2FC|>1=%d >2=%d | FDR<0.05=%d FDR<0.10=%d 最小FDR=%.3g\n",
    tag,D$A$ntree,length(D$A$gardens),D$A$ngene,sum(abs(r$logFC)>1),sum(abs(r$logFC)>2),
    sum(r$adj.P.Val<0.05),sum(r$adj.P.Val<0.10),min(r$adj.P.Val))) }
cat("\n====== 主/敏并列（指纹校正 90 主，91 原标签敏感，主不覆盖敏）======\n")
rep1("90 指纹校正[主]",D90); rep1("91 原标签[敏]",D91)
g<-intersect(rownames(D90$res),rownames(D91$res))
cat(sprintf("90↔91 效应量：全基因(%d) r=%.4f | 方向一致 %.1f%%\n",length(g),
    cor(D90$res[g,"logFC"],D91$res[g,"logFC"]),100*mean(sign(D90$res[g,"logFC"])==sign(D91$res[g,"logFC"]))))

gm<-D90$A$gm; gd<-D90$A$gardens; obs<-sum(abs(fc_of(gm,gd,ANCIENT))>1)
perm<-sapply(combn(gd,3,simplify=FALSE),function(a) sum(abs(fc_of(gm,gd,a))>1))
cat(sprintf("\n园级置换(90主) 观测=%d 互异值%d 最小可达P=%d/20=%.2f 观测为最大值:%s（总体推断以 P=0.10 为界）\n",
    obs,length(unique(perm)),sum(perm==obs),sum(perm==obs)/20,ifelse(obs==max(perm),"是","否")))
res<-D90$res; top<-rownames(res)[order(-abs(res$logFC))][1:200]; dir0<-sign(res[top,"logFC"])
cat("\n=== 删园脆弱性(全基因 r 为主) ===\n")
for(gg in gd){ k<-gd!=gg; fcv<-fc_of(gm[,k,drop=FALSE],gd[k],ANCIENT); gc2<-intersect(names(fcv),rownames(res))
  cat(sprintf("  删%-7s |log2FC|>1=%5d 全基因r=%.3f | top200方向一致%.1f%%\n",gg,sum(abs(fcv)>1),
      cor(fcv[gc2],res[gc2,"logFC"]),100*mean(sign(fcv[intersect(top,names(fcv))])==dir0[match(intersect(top,names(fcv)),top)]))) }

write.csv(D90$res,file.path(OUT,"a1_v8_gene_effects_90_dnacorr.csv"))
write.csv(D91$res,file.path(OUT,"a1_v8_gene_effects_91_orig.csv"))
write.csv(leaf90[,c("原始样本ID","园","类型","田间树","flowcell","遗传分量ID")],file.path(OUT,"a1_v8_meta_90.csv"),row.names=FALSE)
writeLines(capture.output(sessionInfo()),file.path(OUT,"a1_v8_sessionInfo.txt"))
saveRDS(list(D90=D90,D91=D91,leaf90=leaf90,leaf91=leaf91,perm=perm),file.path(OUT,"a1_v8.rds"))
cat(sprintf("\nmeta 类型(90主): %s\nv8 产物已落盘(a1_v8_*)。\n",paste(names(table(leaf90$类型)),table(leaf90$类型),sep="=",collapse=" ")))
