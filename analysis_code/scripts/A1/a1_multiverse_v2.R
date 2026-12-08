#!/usr/bin/env Rscript
# ============================================================================
# 原版(a1_multiverse.R)的三处结构问题,本版逐条修正:
#  ① 【过滤在不同单位上执行】原版先聚合再过滤,于是"CPM>1 至少3列"在树分支是"至少3棵树"、
#     在园分支是"至少3个园",同名不同义,保留基因数甚至方向相反。
#     → v2 在【样本层】一次性确定基因宇宙,所有规格共用,过滤单位统一为"90 个样本"。
#  ② 【标签对比未隔离】原版把"91 原标签 vs 90 订正"当作树号订正的效应,中间隔着删 BL12。
#     → v2 只比较 90剔孤儿 vs 90剔孤儿+树号订正,严格隔离树号订正这一个操作。
#  ③ 【不同 estimand 混合汇总】原版把"树→园"(等权树平均)与"直接按园"(按测序量隐式加权)
#     混在一起求中位数。→ v2 两个层级【分别汇总、不合并】,并在输出中显式标注 estimand 不同。
# 【预注册规格】(写在跑之前,结果出来后不得增删):
#   过滤 4 种 × 归一化 3 种 × 聚合 2 种 × 检验 2 种 × 标签 2 种 = 96 个结果
#   过滤:filterByExpr(样本层,不带 group) / filterByExpr(样本层,group=类型) /
#        CPM>1 至少 10 个样本 / CPM>0.5 至少 20 个样本      ← 全部在样本层判定
#   归一化:TMM / upperquartile / none
#   聚合:树→园(等权) / 直接按园(汇总计数)   ← 分别汇总,不合并
#   检验:limma(园均值) / 园级穷举精确置换
# ============================================================================
suppressMessages({library(edgeR); library(limma)})
set.seed(20260725)
OLD <- file.path(Sys.getenv("DATA_DIR", "."), "analysis/A1")
OUT <- file.path(Sys.getenv("DATA_DIR", "."), "project/_analysis/70_robustness_full_swap_20261114")
ANCIENT <- c("困鹿山","景迈","邦崴")
REASSIGN <- c(BL3="B-田间树2", KL9="K-田间树2"); ORPHAN <- "BL12"

cnt <- read.delim(file.path(Sys.getenv("DATA_DIR", "."), "analysis/02_transcriptome_zijuan/counts_all_90leaf.txt"), comment.char="#", check.names=FALSE)
rownames(cnt) <- cnt$Geneid
mat <- as.matrix(cnt[,-(1:6)]); colnames(mat) <- sub("\\.sorted\\.bam$","",basename(colnames(mat)))
brg <- read.csv(file.path(Sys.getenv("DATA_DIR", "."), "sample_ids/03_vendor_delivery_manifests/R2306桥接表_由MyPassport文件夹名解出_20260716.csv"),
                stringsAsFactors=FALSE, fileEncoding="UTF-8")
r2m <- setNames(brg$原始采样编号, brg$华大交付名); colnames(mat) <- ifelse(colnames(mat)%in%names(r2m), r2m[colnames(mat)], colnames(mat))
m  <- read.csv(file.path(Sys.getenv("DATA_DIR", "."), "metadata/冻结映射表_canonical_v4_20260718.csv"),
               fileEncoding="UTF-8-BOM", stringsAsFactors=FALSE)
ft <- readRDS(file.path(Sys.getenv("DATA_DIR", "."), "analysis/chain_audit/field_tree.rds")); fmap <- setNames(ft$field$田间树, ft$field$采样号)
L0 <- m[m$组学=="转录组" & m$组织=="叶" & m$原始样本ID %in% colnames(mat), ]
L0$田间树 <- fmap[L0$原始样本ID]; L0 <- L0[!is.na(L0$田间树),]
L0 <- L0[L0$原始样本ID != ORPHAN, ]                       # ② 两个版本都已剔孤儿
stopifnot("应为 90 个样本" = nrow(L0)==90)
SUB <- mat[, L0$原始样本ID, drop=FALSE]
type_of <- function(g) factor(ifelse(g %in% ANCIENT,"古树","栽培型"), levels=c("栽培型","古树"))

mk <- function(v){ L <- L0
  if(v %in% c("90_剔孤儿+树号订正","90_完整互换")) for(s in names(REASSIGN)) L$田间树[L$原始样本ID==s] <- REASSIGN[s]
  if(v=="90_完整互换"){ stopifnot(fmap[["KL7"]]=="K-田间树2"); L$田间树[L$原始样本ID=="KL7"] <- fmap[["KL9"]] }
  data.frame(sample=L$原始样本ID, garden=L$园, tree=L$田间树, stringsAsFactors=FALSE) }

## ---------- ① 基因宇宙:在【样本层】一次性确定,所有规格共用 ----------
ty_samp <- type_of(L0$园)
ysamp <- DGEList(SUB)
FILT <- list(
  `fbE(样本层)`        = suppressWarnings(filterByExpr(ysamp)),
  `fbE(样本层,group)`  = suppressWarnings(filterByExpr(ysamp, group=ty_samp)),
  `CPM>1 至少10样`     = rowSums(cpm(ysamp) > 1)   >= 10,
  `CPM>0.5 至少20样`   = rowSums(cpm(ysamp) > 0.5) >= 20)
cat("=== 基因宇宙(全部在样本层判定,单位统一为 90 个样本)===\n")
for(n in names(FILT)) cat(sprintf("  %-20s %d 个基因\n", n, sum(FILT[[n]])))

agg <- function(md, level, keep){
  x <- SUB[keep,,drop=FALSE]
  if(level=="树→园"){
    trees <- unique(md$tree)
    tc <- sapply(trees, function(t) rowSums(x[, md$sample[md$tree==t], drop=FALSE])); colnames(tc)<-trees
    list(counts=tc, garden=md$garden[match(trees, md$tree)])
  } else { gs <- unique(md$garden)
    gcm <- sapply(gs, function(g) rowSums(x[, md$sample[md$garden==g], drop=FALSE])); colnames(gcm)<-gs
    list(counts=gcm, garden=gs) } }

run1 <- function(md, keep, norm, level, test){
  a <- agg(md, level, keep)
  y <- DGEList(a$counts); if(norm!="none") y <- suppressMessages(calcNormFactors(y, method=norm))
  lc <- cpm(y, log=TRUE, prior.count=2)
  gs <- unique(a$garden); gm <- sapply(gs, function(g) rowMeans(lc[, a$garden==g, drop=FALSE])); colnames(gm)<-gs
  tt <- type_of(gs)
  if(test=="limma") return(sum(topTable(eBayes(lmFit(gm, model.matrix(~tt))), coef=2, number=Inf, sort.by="none")$adj.P.Val < 0.05))
  obs <- gs %in% ANCIENT; AS <- combn(length(gs), sum(obs))
  lfc <- rowMeans(gm[,obs,drop=FALSE]) - rowMeans(gm[,!obs,drop=FALSE])
  ps <- vapply(seq_len(ncol(AS)), function(j){ ing <- seq_along(gs) %in% AS[,j]
    rowMeans(gm[,ing,drop=FALSE]) - rowMeans(gm[,!ing,drop=FALSE]) }, numeric(nrow(gm)))
  sum(p.adjust(rowMeans(abs(ps) >= abs(lfc)-1e-12), "BH") < 0.05) }

VERS <- c("90_仅剔孤儿","90_剔孤儿+树号订正","90_完整互换")
res <- list()
for(v in VERS) for(f in names(FILT)) for(nm in c("TMM","upperquartile","none")) for(lv in c("树→园","直接按园")) for(te in c("limma","exact_perm"))
  res[[length(res)+1]] <- data.frame(版本=v, 过滤=f, 归一化=nm, 聚合=lv, 检验=te,
                                     基因数=sum(FILT[[f]]), 命中=run1(mk(v), FILT[[f]], nm, lv, te))
D <- do.call(rbind, res)
stopifnot("应为 144 个结果" = nrow(D)==144)
## 硬门：前两个版本必须与稿件既有产物逐条相同
old <- readRDS(file.path(OLD,"a1_multiverse_v2.rds"))
K <- c("版本","过滤","归一化","聚合","检验")
mg <- merge(old[,c(K,"命中")], D[,c(K,"命中")], by=K, suffixes=c(".old",".new"))
stopifnot("旧产物应为 96 条" = nrow(old)==96, "合并后应为 96 条" = nrow(mg)==96, "前两版与稿件产物不一致" = all(mg$命中.old==mg$命中.new))
cat("硬门通过：前两版 96 条与稿件产物逐条相同\n")
write.csv(D, file.path(OUT,"multiverse_144.csv"), row.names=FALSE, fileEncoding="UTF-8")
saveRDS(D, file.path(OUT,"a1_multiverse_v2.rds"))

cat(sprintf("\n=== 共 %d 个结果(预注册规格,未增删)===\n", nrow(D)))
for(lv in c("树→园","直接按园")){
  cat(sprintf("\n--- 聚合层级:%s %s ---\n", lv, ifelse(lv=="直接按园","(estimand 与上者不同,不与之合并汇总)","(v8 主规格)")))
  for(te in c("limma","exact_perm")){
    d <- D[D$聚合==lv & D$检验==te,]
    for(v in VERS){ dd <- d[d$版本==v,]
      cat(sprintf("  %-10s %-20s 命中 中位 %5.1f  范围 %d–%d  给0 %d/%d\n", te, v,
          median(dd$命中), min(dd$命中), max(dd$命中), sum(dd$命中==0), nrow(dd))) } } }
cat("\n=== 隔离树号订正的成对差(同一规格,90剔孤儿 → 90订正)===\n")
for(lv in c("树→园","直接按园")) for(te in c("limma","exact_perm")){
  a <- D[D$版本=="90_仅剔孤儿" & D$聚合==lv & D$检验==te,]
  b <- D[D$版本=="90_剔孤儿+树号订正" & D$聚合==lv & D$检验==te,]
  k <- paste(a$过滤,a$归一化); mm <- merge(data.frame(k=k,a=a$命中), data.frame(k=paste(b$过滤,b$归一化),b=b$命中), by="k")
  cat(sprintf("  %-8s %-10s 更多 %d / 持平 %d / 更少 %d(共 %d 条规格)\n", lv, te,
      sum(mm$b>mm$a), sum(mm$b==mm$a), sum(mm$b<mm$a), nrow(mm))) }
cat("\n=== 成对差(同一规格):稿件订正版 → 完整互换版;仅剔孤儿 → 完整互换版 ===\n")
for(pr in list(c("90_剔孤儿+树号订正","90_完整互换"), c("90_仅剔孤儿","90_完整互换")))
 for(lv in c("树→园","直接按园")) for(te in c("limma","exact_perm")){
  a <- D[D$版本==pr[1] & D$聚合==lv & D$检验==te,]; b <- D[D$版本==pr[2] & D$聚合==lv & D$检验==te,]
  mm <- merge(data.frame(k=paste(a$过滤,a$归一化),a=a$命中), data.frame(k=paste(b$过滤,b$归一化),b=b$命中), by="k")
  cat(sprintf("  %s→%s %-8s %-10s 更多 %d / 持平 %d / 更少 %d\n", pr[1], pr[2], lv, te, sum(mm$b>mm$a), sum(mm$b==mm$a), sum(mm$b<mm$a))) }
cat("\n=== 树→园 + limma 的 12 条规格逐条 ===\n")
w <- D[D$聚合=="树→园" & D$检验=="limma",]
print(reshape(w[,c("版本","过滤","归一化","命中")], idvar=c("过滤","归一化"), timevar="版本", direction="wide"), row.names=FALSE)
writeLines(capture.output(sessionInfo()), file.path(OUT,"sessionInfo.txt"))
cat("\n完成。产物 a1_multiverse_v2.rds\n")
