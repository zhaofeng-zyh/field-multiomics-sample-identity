#!/usr/bin/Rscript
# 目的：① 独立复现 seed 序列与 perm_within_garden，验证 tsv 未被手改
#      ② 独立复算三个关键数
#      ③ 量化「置换到底斩断了多少树级遗传连接」——本次复核的反驳角度核心
PRJ <- file.path(Sys.getenv("DATA_DIR", "."), "project")
P   <- file.path(PRJ,"_analysis/24_P4_4.1_4.2_20260902")
PR  <- file.path(P,"out/prep")
D26 <- file.path(PRJ,"_analysis/26_permutation_extension_20260903")
NP  <- as.integer(Sys.getenv("PV_NPERM","200"))

meta <- read.delim(file.path(PR,"tree_meta_pred.tsv"), check.names=FALSE)
ged  <- read.delim(file.path(PR,"geno_dosage71.tsv"), check.names=FALSE)
POS  <- ged[,1:2]; DOS0 <- as.matrix(ged[,-(1:2)])
tr28 <- meta$tree[meta$n_met_main>0]
gar  <- setNames(meta$garden[match(tr28,meta$tree)], tr28)

cat("### 0. 环境与输入\n")
cat(sprintf("R=%s node=%s\n", getRversion(), Sys.info()[["nodename"]]))
cat(sprintf("DOS0 dim=%dx%d  n_tr28=%d  tr28 全在 DOS0 列名中: %s\n",
    nrow(DOS0), ncol(DOS0), length(tr28), all(tr28 %in% colnames(DOS0))))
cat("园规模: "); print(table(gar))

## ---- ① seed 序列独立复现 ----
cat("\n### 1. seed 序列与置换的独立复现\n")
set.seed(20260903); seeds200 <- sample(1e6, NP)
set.seed(20260903); seeds5   <- sample(1e6, 5)
cat("前5个 seed(NPERM=200):", head(seeds200,5), "\n")
cat("seeds(NPERM=5)       :", seeds5, "\n")
cat("前5 seed 一致(证明 NPERM 参数化未改动 seed 序列):", identical(as.integer(head(seeds200,5)), as.integer(seeds5)), "\n")

perm_within_garden <- function(seed){
  set.seed(seed)
  mp <- setNames(tr28, tr28)
  for (g in unique(meta$garden[match(tr28,meta$tree)])){
    tg <- tr28[meta$garden[match(tr28,meta$tree)]==g]
    mp[tg] <- sample(tg)
  }
  list(mp=mp, moved=sum(mp!=names(mp)))
}
perms <- lapply(seeds200, perm_within_garden)
moved_rep <- sapply(perms, `[[`, "moved")

tsv <- read.delim(file.path(D26,"perm200_result.tsv"), check.names=FALSE)
cat(sprintf("tsv 行数=%d\n", nrow(tsv)))
cat("seed 列与独立复现完全一致:", identical(as.integer(tsv$seed), as.integer(seeds200)), "\n")
cat("moved 列与独立复现完全一致:", identical(as.integer(tsv$moved), as.integer(moved_rep)), "\n")
cat(sprintf("moved: min=%d max=%d mean=%.4f  | 理论 E[moved]=28-6园=%.1f\n",
    min(moved_rep), max(moved_rep), mean(moved_rep), 28-length(unique(gar))))

## ---- ② 三个关键数独立复算 ----
cat("\n### 2. 关键数独立复算\n")
nsig <- sum(tsv$p < 0.05); nge <- sum(tsv$median_dr >= 0.4621)
cat(sprintf("p<0.05        : %d/%d = %.2f%%\n", nsig, nrow(tsv), 100*nsig/nrow(tsv)))
cat(sprintf("dr >= 0.4621  : %d/%d = %.2f%%\n", nge, nrow(tsv), 100*nge/nrow(tsv)))
cat(sprintf("派生 p=(k+1)/(N+1) = %.6f\n", (nge+1)/(nrow(tsv)+1)))
cat(sprintf("dr 中位=%.6f 范围=%.4f~%.4f\n", median(tsv$median_dr), min(tsv$median_dr), max(tsv$median_dr)))
cat(sprintf("阈值敏感性: dr0 只以 4 位小数留痕(0.4621 => 真值∈[0.46205,0.46215))\n"))
cat(sprintf("  >=0.46205 -> %d (p=%.6f);  >=0.46215 -> %d (p=%.6f)\n",
    sum(tsv$median_dr>=0.46205), (sum(tsv$median_dr>=0.46205)+1)/201,
    sum(tsv$median_dr>=0.46215), (sum(tsv$median_dr>=0.46215)+1)/201))
cat(sprintf("  落在该区间内的置换值: %s\n",
    paste(sprintf("%.8f(seed=%d)", tsv$median_dr[tsv$median_dr>=0.46205 & tsv$median_dr<0.46215],
                  tsv$seed[tsv$median_dr>=0.46205 & tsv$median_dr<0.46215]), collapse=", ")))

## ---- ③ 置换强度：K 结构被斩断了多少 ----
cat("\n### 3. 置换强度 —— 本次复核的核心反驳角度\n")
build_K <- function(DOSx, trn, alln){
  Dtr <- DOSx[, trn, drop=FALSE]
  missr <- rowMeans(is.na(Dtr)); p <- rowMeans(Dtr,na.rm=TRUE)/2
  keep <- which(missr<=0.20 & !is.na(p) & pmin(p,1-p)>=0.05)
  Dimp <- Dtr[keep,,drop=FALSE]
  for (i in seq_len(nrow(Dimp))){ na<-is.na(Dimp[i,]); if(any(na)) Dimp[i,na]<-2*p[keep[i]] }
  o <- order(POS$chrom[keep], POS$pos[keep]); keep<-keep[o]; Dimp<-Dimp[o,,drop=FALSE]
  sel <- logical(length(keep))
  for (i in seq_along(keep)){
    ok <- TRUE; js <- which(sel)
    for (j in rev(js)){
      if (POS$chrom[keep[j]]!=POS$chrom[keep[i]] || POS$pos[keep[i]]-POS$pos[keep[j]]>50000) break
      r2 <- suppressWarnings(cor(Dimp[i,],Dimp[j,]))^2
      if (!is.na(r2) && r2>0.8){ ok<-FALSE; break }
    }
    sel[i] <- ok
  }
  s <- keep[sel]; ps <- p[s]
  W <- sweep(DOSx[s, alln, drop=FALSE],1,2*ps,"-"); W[is.na(W)]<-0
  G <- t(W)%*%W/(2*sum(ps*(1-ps))); itr <- match(trn, alln)
  G/mean(diag(G)[itr])
}
K <- build_K(DOS0, tr28, tr28)
cat(sprintf("K(28x28) 建成, n_sites 后过滤; diag 均值=%.4f\n", mean(diag(K))))
od <- which(upper.tri(K), arr.ind=TRUE)
same <- gar[rownames(K)[od[,1]]] == gar[rownames(K)[od[,2]]]
cat(sprintf("园内 off-diag 均值=%.4f (n=%d)   园间 off-diag 均值=%.4f (n=%d)\n",
    mean(K[upper.tri(K)][same]), sum(same), mean(K[upper.tri(K)][!same]), sum(!same)))
cat("\n各园内 off-diag K（越接近常数 => 园内个体越近克隆 => 园内置换越接近空操作）:\n")
for (g in unique(gar)){
  ii <- which(gar[rownames(K)]==g); sub <- K[ii,ii]; v <- sub[upper.tri(sub)]
  cat(sprintf("  %-8s n=%d  mean=%.4f sd=%.4f  (sd/极差 vs 全局园间对比=%.4f)\n",
      g, length(ii), mean(v), sd(v), sd(v)/(mean(K[upper.tri(K)][same])-mean(K[upper.tri(K)][!same]))))
}
# 每次置换后 K 的实际改变量
Kperm_sim <- sapply(perms, function(pp){
  idx <- match(unname(pp$mp[rownames(K)]), rownames(K))
  Kp <- K[idx, idx]
  c(cor = cor(K[upper.tri(K)], Kp[upper.tri(Kp)]),
    mad = mean(abs(K[upper.tri(K)] - Kp[upper.tri(Kp)])))
})
cat(sprintf("\n置换后 K 与原 K 的 off-diag 相关: 中位=%.4f 范围=%.4f~%.4f\n",
    median(Kperm_sim["cor",]), min(Kperm_sim["cor",]), max(Kperm_sim["cor",])))
cat(sprintf("置换后 K 平均绝对改变量: 中位=%.4f （对照：园内-园间均值差=%.4f）\n",
    median(Kperm_sim["mad",]), mean(K[upper.tri(K)][same])-mean(K[upper.tri(K)][!same])))

cat("\n### 4. 置换强度 与 结果 的关系（若强相关=>「置换不彻底」解释成立）\n")
for (nm in c("moved")) {
  ct <- cor.test(tsv[[nm]], tsv$median_dr, method="spearman", exact=FALSE)
  cat(sprintf("Spearman(%s, median_dr) rho=%+.4f p=%.4g\n", nm, ct$estimate, ct$p.value))
}
ct <- cor.test(Kperm_sim["cor",], tsv$median_dr, method="spearman", exact=FALSE)
cat(sprintf("Spearman(K相似度, median_dr) rho=%+.4f p=%.4g\n", ct$estimate, ct$p.value))
ct <- cor.test(Kperm_sim["mad",], tsv$median_dr, method="spearman", exact=FALSE)
cat(sprintf("Spearman(K改变量, median_dr) rho=%+.4f p=%.4g\n", ct$estimate, ct$p.value))
cat(sprintf("按 moved 分组的 median_dr 中位: %s\n",
    paste(sprintf("moved=%s:%.3f(n=%d)", names(tapply(tsv$median_dr,tsv$moved,median)),
                  tapply(tsv$median_dr,tsv$moved,median), table(tsv$moved)), collapse="  ")))

cat("\n### 5. 检验统计量本身的标定（10 个模块 Wilcoxon）\n")
cat(sprintf("n=10 双侧精确符号秩最小可能 p = %.9f；阳性对照报的 p=0.001953 == 该下限: %s\n",
    2/2^10, isTRUE(all.equal(2/2^10, 0.001953125))))
cat(sprintf("置换分布中 p 取到该下限的次数: %d/%d\n", sum(abs(tsv$p-0.001953125)<1e-9), nrow(tsv)))
cat(sprintf("置换分布中 median_dr>0 的次数: %d/%d\n", sum(tsv$median_dr>0), nrow(tsv)))
cat("\n[PV] done\n")
