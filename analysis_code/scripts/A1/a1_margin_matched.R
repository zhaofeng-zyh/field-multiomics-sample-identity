# 2026-11-14 完整互换版：REASSIGN 加 KL7→K-田间树4；OUT 改到 75 号目录。其余逐字同原脚本。
# ============================================================================
#
# 【要解决的问题】报告 §7.1b 按基线 |logFC| 分层("低50%/中40%/高10%")比较符号翻转率,
# 但报告 §408 自己已指出该指标信息量有限:符号翻转要求 |Δ| > 基线裕量,
# 高层基因(阈值 |logFC|>1.156,基线中位仅 0.3093)本就离零最远、需要更大扰动才跨零,
# 因此【层间】翻转率的巨大差异部分是分层方式的机械结果,不是锐利的机制证据。
#
# 【本脚本的做法】把基线裕量作为【匹配变量】而非分层展示变量:
#   ① 按基线 |logFC| 的十分位把基因切成 10 个窄箱(箱内裕量近似相同);
#   ② 在【每个箱内】比较三条臂 → 裕量被匹配掉,残余差异才是错误模式的真实作用;
#   ③ 同时报告裕量无关的量 |ΔlogFC| 的箱内分布 —— 若 |Δ| 本身随裕量变化,
#      说明扰动非同质,匹配比较仍须谨慎解读,这一点必须照实报告。
#
# 三条臂沿用 a1_factorial_fields.R 的【已对齐算子】(全部双向交换、保持身份行多重集与树数),
# 剂量固定为总错配样本数 = 6(该脚本研究过的最大剂量,信号最强,便于看清差异)。
# 产物 a1_margin_matched.rds/.log —— 落持久实盘。
# ============================================================================
suppressMessages({library(edgeR); library(limma)})
set.seed(20260726)
OUT <- file.path(Sys.getenv("DATA_DIR", "."), "project/_analysis/75_A1_series_full_swap_20261114/out")
ANCIENT <- c("困鹿山","景迈","邦崴")
FT_V4 <- file.path(Sys.getenv("DATA_DIR", "."), "metadata/冻结映射表_canonical_v4_20260718.csv")
REASSIGN <- c(BL3="B-田间树2", KL9="K-田间树2", KL7="K-田间树4")
REPS <- as.integer(Sys.getenv("MM_REPS", "300")); TOTAL <- 6; NBIN <- 10
# 冒烟测试(REPS<50)一律写 _smoke 后缀,绝不污染正式产物路径。
# 起因:此前正式路径上停着 reps=2 的冒烟 rds,出图脚本读到后画出一张"看着正常"的错图。
SUFFIX <- if(REPS < 50) sprintf("_smoke%d", REPS) else ""
if(nzchar(SUFFIX)) cat(sprintf("*** 冒烟模式 REPS=%d,产物写 %s 后缀,不得用于报告 ***\n", REPS, SUFFIX))

## ---------- 数据装载(与 a1_factorial_fields.R 完全同源) ----------
cnt <- read.delim(file.path(Sys.getenv("DATA_DIR", "."), "analysis/02_transcriptome_zijuan/counts_all_90leaf.txt"),
                  comment.char="#", check.names=FALSE)
rownames(cnt) <- cnt$Geneid
mat <- as.matrix(cnt[,-(1:6)]); colnames(mat) <- sub("\\.sorted\\.bam$","",basename(colnames(mat)))
brg <- read.csv(file.path(Sys.getenv("DATA_DIR", "."), "sample_ids/03_vendor_delivery_manifests/R2306桥接表_由MyPassport文件夹名解出_20260716.csv"),
                stringsAsFactors=FALSE, fileEncoding="UTF-8")
r2m <- setNames(brg$原始采样编号, brg$华大交付名)
colnames(mat) <- ifelse(colnames(mat) %in% names(r2m), r2m[colnames(mat)], colnames(mat))
m  <- read.csv(FT_V4, fileEncoding="UTF-8-BOM", stringsAsFactors=FALSE)
ft <- readRDS(file.path(Sys.getenv("DATA_DIR", "."), "analysis/chain_audit/field_tree.rds"))
field_map <- setNames(ft$field$田间树, ft$field$采样号)
L <- m[m$组学=="转录组" & m$组织=="叶" & m$原始样本ID %in% colnames(mat) & m$纳排状态=="纳入", ]
tr <- field_map[L$原始样本ID]
for(s in names(REASSIGN)) if(s %in% L$原始样本ID) tr[L$原始样本ID==s] <- REASSIGN[s]
L$田间树 <- tr; L <- L[!is.na(L$田间树),]
SUB <- mat[, L$原始样本ID, drop=FALSE]
meta0 <- data.frame(sample=L$原始样本ID, garden=L$园, tree=L$田间树, stringsAsFactors=FALSE)
stopifnot(nrow(meta0)==90, length(unique(meta0$tree))==71, length(unique(meta0$garden))==6)

## ---------- 注入算子(逐字沿用析因版,三条臂全部双向交换) ----------
inject_pair <- function(md, k, cross=TRUE){
  ag <- intersect(unique(md$garden), ANCIENT); cg <- setdiff(unique(md$garden), ANCIENT)
  if(cross){ g1 <- sample(ag,1); g2 <- sample(cg,1) }
  else { pool <- if(runif(1)<0.5) ag else cg; gs <- sample(pool,2); g1 <- gs[1]; g2 <- gs[2] }
  i1 <- which(md$garden==g1); i2 <- which(md$garden==g2)
  if(k > min(length(i1), length(i2)))
    stop(sprintf("请求 k=%d 超过园 %s(%d 样)或 %s(%d 样) —— 拒绝静默削减", k, g1, length(i1), g2, length(i2)), call.=FALSE)
  s1 <- sample(i1,k); s2 <- sample(i2,k)
  tmp <- md[s1, c("garden","tree")]
  md[s1, c("garden","tree")] <- md[s2, c("garden","tree")]
  md[s2, c("garden","tree")] <- tmp
  md
}
inject_tree_swap <- function(md, k){
  gs <- unique(md$garden); need <- k; guard <- 0
  while(need > 0 && guard < 200){
    guard <- guard + 1
    g <- sample(gs,1); idx <- which(md$garden==g)
    if(length(idx) < 2) next
    p <- sample(idx,2)
    if(md$tree[p[1]]==md$tree[p[2]]) next
    tmp <- md$tree[p[1]]; md$tree[p[1]] <- md$tree[p[2]]; md$tree[p[2]] <- tmp
    need <- need - 1
  }
  md
}
INV0 <- list(ntree=length(unique(meta0$tree)), rows=sort(paste(meta0$garden, meta0$tree)))
check_inv <- function(md, tag){
  if(length(unique(md$tree)) != INV0$ntree)
    stop(sprintf("[%s] 树数由 %d 变为 %d —— 算子未对齐", tag, INV0$ntree, length(unique(md$tree))), call.=FALSE)
  if(!identical(sort(paste(md$garden, md$tree)), INV0$rows))
    stop(sprintf("[%s] 身份行多重集被改变 —— 算子未对齐", tag), call.=FALSE)
  md
}

## ---------- 聚合与检验(同源) ----------
tree_counts <- function(md){
  ng <- tapply(md$garden, md$tree, function(x) length(unique(x)))
  stopifnot(all(ng==1L))
  trees <- unique(md$tree)
  tc <- sapply(trees, function(t) rowSums(SUB[, md$sample[md$tree==t], drop=FALSE]))
  colnames(tc) <- trees
  list(counts=tc, garden=md$garden[match(trees, md$tree)])
}
x0 <- tree_counts(meta0)
genes_fixed <- rownames(x0$counts)[suppressWarnings(filterByExpr(DGEList(x0$counts)))]
cat(sprintf("固定基因集: %d 个;剂量=总错配 %d 样;每臂重复 %d 次\n", length(genes_fixed), TOTAL, REPS))
garden_matrix <- function(md){
  x <- tree_counts(md)
  y <- suppressMessages(calcNormFactors(DGEList(x$counts[genes_fixed,,drop=FALSE])))
  lc <- cpm(y, log=TRUE, prior.count=2)
  gs <- unique(x$garden)
  gm <- sapply(gs, function(g) rowMeans(lc[, x$garden==g, drop=FALSE])); colnames(gm) <- gs
  gm
}
eff <- function(gm){
  obs <- colnames(gm) %in% ANCIENT
  rowMeans(gm[,obs,drop=FALSE]) - rowMeans(gm[,!obs,drop=FALSE])
}
base_lfc <- eff(garden_matrix(meta0))
BASE_ABS <- abs(base_lfc)

## ---------- 裕量分箱:按基线 |logFC| 十分位 ----------
qb  <- quantile(BASE_ABS, probs=seq(0,1,length.out=NBIN+1))
qb[1] <- -Inf; qb[NBIN+1] <- Inf
bin <- cut(BASE_ABS, qb, labels=FALSE, include.lowest=TRUE)
bin_med <- tapply(BASE_ABS, bin, median)      # 每箱的基线裕量中位(匹配变量的取值)
bin_n   <- as.integer(table(bin))
cat("\n=== 裕量分箱(基线|logFC|十分位) ===\n")
for(b in 1:NBIN) cat(sprintf("  箱%2d  n=%5d  基线|logFC|中位=%.4f  区间[%.4f, %.4f]\n",
                             b, bin_n[b], bin_med[b], max(qb[b],0), qb[b+1]))

## ---------- 三条臂,箱内累加 ----------
ARMS <- list("A 跨类型园对调"=function(md) check_inv(inject_pair(md, TOTAL/2, cross=TRUE ), "A"),
             "B 同类型园对调"=function(md) check_inv(inject_pair(md, TOTAL/2, cross=FALSE), "B"),
             "C 园内换树"    =function(md) check_inv(inject_tree_swap(md, TOTAL/2),        "C"))
acc <- list()
for(nm in names(ARMS)){
  flip_sum <- numeric(NBIN); ad_sum <- numeric(NBIN); big_sum <- numeric(NBIN)
  rel_sum  <- numeric(NBIN); cnt <- numeric(NBIN)
  ad_all <- vector("list", NBIN)                     # 存少量样本用于分位数
  for(r in seq_len(REPS)){
    z  <- eff(garden_matrix(ARMS[[nm]](meta0)))
    d  <- z - base_lfc; ad <- abs(d)
    fl <- as.numeric(sign(z) != sign(base_lfc))
    flip_sum <- flip_sum + tapply(fl, bin, sum)
    ad_sum   <- ad_sum   + tapply(ad, bin, sum)
    big_sum  <- big_sum  + tapply(as.numeric(ad > 0.5), bin, sum)
    rel_sum  <- rel_sum  + tapply(ad / pmax(BASE_ABS, 0.05), bin, sum)
    cnt      <- cnt + bin_n
    if(r <= 30) for(b in 1:NBIN) ad_all[[b]] <- c(ad_all[[b]], ad[bin==b])
    if(r %% 100 == 0) cat(sprintf("  [%s] %d/%d\n", nm, r, REPS))
  }
  acc[[nm]] <- data.frame(bin=1:NBIN, margin=as.numeric(bin_med), n=bin_n,
                          flip_rate = as.numeric(flip_sum/cnt),
                          dlfc_mean = as.numeric(ad_sum/cnt),
                          dlfc_p90  = sapply(ad_all, function(v) unname(quantile(v,.90))),
                          big05     = as.numeric(big_sum/cnt),
                          rel_mean  = as.numeric(rel_sum/cnt),
                          arm = nm, stringsAsFactors=FALSE)
}
res <- do.call(rbind, acc); rownames(res) <- NULL

cat("\n=== 裕量匹配比较(总错配 6 样;每箱内基线裕量近似相同) ===\n")
cat(sprintf("%-6s %-9s %8s %8s %8s %8s\n", "箱", "基线裕量", "A跨类型", "B同类型", "C换树", "A/C倍数"))
for(b in 1:NBIN){
  a <- res$flip_rate[res$bin==b & res$arm=="A 跨类型园对调"]
  bb<- res$flip_rate[res$bin==b & res$arm=="B 同类型园对调"]
  cc<- res$flip_rate[res$bin==b & res$arm=="C 园内换树"]
  cat(sprintf("%-6d %-9.4f %8.4f %8.4f %8.4f %8s\n", b, bin_med[b], a, bb, cc,
              if(cc>0) sprintf("%.1f", a/cc) else "Inf"))
}
cat("\n=== 裕量无关量:|ΔlogFC| 均值(检验扰动是否同质) ===\n")
cat(sprintf("%-6s %-9s %8s %8s %8s\n", "箱", "基线裕量", "A跨类型", "B同类型", "C换树"))
for(b in 1:NBIN){
  cat(sprintf("%-6d %-9.4f %8.4f %8.4f %8.4f\n", b, bin_med[b],
      res$dlfc_mean[res$bin==b & res$arm=="A 跨类型园对调"],
      res$dlfc_mean[res$bin==b & res$arm=="B 同类型园对调"],
      res$dlfc_mean[res$bin==b & res$arm=="C 园内换树"]))
}
## ---------- 扰动的标度指数:|Δ| ~ margin^beta ----------
# 若 beta≈0 → 扰动与裕量无关(加性),匹配比较干净;
# 若 beta≈1 → 扰动与裕量成正比(乘性),则翻转率跨箱应大致恒定;
# 实测介于两者之间(0<beta<1)时,翻转率必然随裕量下降 —— 这一机械成分须在报告中明说。
cat("\n=== 扰动标度指数(log|Δ|均值 对 log 基线裕量 回归) ===\n")
beta <- sapply(unique(res$arm), function(a){
  d <- res[res$arm==a,]
  unname(coef(lm(log(d$dlfc_mean) ~ log(d$margin)))[2])
})
for(a in names(beta)) cat(sprintf("  %-16s beta = %.3f\n", a, beta[a]))
cat("\n=== 尺度无关量:|Δ| / 基线裕量(均值) ===\n")
cat(sprintf("%-6s %-9s %8s %8s %8s\n", "箱", "基线裕量", "A跨类型", "B同类型", "C换树"))
for(b in 1:NBIN)
  cat(sprintf("%-6d %-9.4f %8.3f %8.3f %8.3f\n", b, bin_med[b],
      res$rel_mean[res$bin==b & res$arm=="A 跨类型园对调"],
      res$rel_mean[res$bin==b & res$arm=="B 同类型园对调"],
      res$rel_mean[res$bin==b & res$arm=="C 园内换树"]))

rr <- range(res$dlfc_mean[res$arm=="A 跨类型园对调"])
cat(sprintf("\nA 臂 |Δ| 均值跨箱范围 %.4f–%.4f(极差比 %.2f 倍)\n", rr[1], rr[2], rr[2]/rr[1]))
cat("→ 若该比值接近 1,说明扰动幅度与基线裕量基本无关、匹配比较干净;\n")
cat("  若明显偏离 1,须在报告中写明扰动非同质、匹配后仍有残余混杂。\n")
saveRDS(list(res=res, base_lfc=base_lfc, bin_edges=qb, bin_med=bin_med,
             beta=beta, reps=REPS, total=TOTAL),
        file.path(OUT, sprintf("a1_margin_matched%s.rds", SUFFIX)))
cat(sprintf("\n完成。产物 a1_margin_matched%s.rds\n", SUFFIX))
