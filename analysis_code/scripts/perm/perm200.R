#!/usr/bin/Rscript
# W2 自设计泄漏探针（区别于 Z 的扰动不变性探针）：园内基因型置换阴性对照
# 原理：把 树↔基因型列 的映射在园内随机置换（园/批次/代谢/折结构全部不动），
#   斩断树级遗传信号但保留园级结构。若流水线无泄漏，E2 gGBLUP 相对 garden+batch 的
#   增益应塌缩至 ~0；若增益仍显著 => 构建链路存在测试树信息泄漏。
# 阳性对照：不置换跑同一实现，应复现 Δr≈+0.46。
suppressMessages(library(parallel))
P  <- file.path(Sys.getenv("DATA_DIR", "."), "project/_analysis/24_P4_4.1_4.2_20260902")
# [C3 2026-09-04 MG2] 输出目录参数化：默认仍是原硬编码路径，复跑可经 PERM200_OUT 改写，
OUTD <- Sys.getenv("PERM200_OUT",
        file.path(Sys.getenv("DATA_DIR", "."), "project/_analysis/26_permutation_extension_20260903"))
dir.create(OUTD, showWarnings = FALSE, recursive = TRUE)
PR <- file.path(P,"out/prep"); MMOD <- 10L
meta <- read.delim(file.path(PR,"tree_meta_pred.tsv"), check.names=FALSE)
met28 <- as.matrix(read.delim(file.path(PR,"met_tree28_intensity.tsv"), row.names=1, check.names=FALSE))
met29 <- met28; comp <- as.matrix(read.delim(file.path(PR,"comp_tree29.tsv"), row.names=1, check.names=FALSE))
ged <- read.delim(file.path(PR,"geno_dosage71.tsv"), check.names=FALSE)
POS <- ged[,1:2]; DOS0 <- as.matrix(ged[,-(1:2)])
exprs <- parse(file.path(P,"scripts/p41_cv.R"))
for (e in exprs){
  if (is.call(e) && identical(as.character(e[[1]]),"<-") &&
      as.character(e[[2]]) %in% c("arm_def","build_modules","build_Krna"))
    eval(e, envir=globalenv())
}
# W2 自写 1 维 profile REML（特征分解，独立于 Z 的 2 参数 L-BFGS-B 实现）
w2_gblup <- function(y,Xtr,Xte,Ktr,Kte){
  n <- length(y); p <- ncol(Xtr)
  eg <- eigen(Ktr, symmetric=TRUE)
  nll <- function(loglam){
    lam <- exp(loglam); d <- lam*eg$values+1
    Vi <- eg$vectors%*%(t(eg$vectors)/d)
    W <- crossprod(Xtr,Vi)%*%Xtr
    b <- solve(W, crossprod(Xtr,Vi)%*%y); r <- y-Xtr%*%b
    q <- as.numeric(t(r)%*%Vi%*%r)
    0.5*(sum(log(d)) + determinant(W)$modulus + (n-p)*log(q))
  }
  o <- optimize(nll, c(-18,18))
  lam <- exp(o$minimum); d <- lam*eg$values+1
  Vi <- eg$vectors%*%(t(eg$vectors)/d)
  W <- crossprod(Xtr,Vi)%*%Xtr
  b <- solve(W, crossprod(Xtr,Vi)%*%y); r <- y-Xtr%*%b
  Ve <- as.numeric(t(r)%*%Vi%*%r)/(n-p); Vu <- lam*Ve
  as.vector(Xte%*%b + Vu*Kte%*%(Vi%*%r)/Ve)
}
fz <- function(r){ r<-r[is.finite(r)]; if(!length(r)) return(NA_real_)
  tanh(mean(atanh(pmin(pmax(r,-0.999999),0.999999)))) }
run_e2 <- function(DOSx){
  DOS <<- DOSx
  A <- arm_def("main28")
  res <- mclapply(A$trees, function(tt){
    trn <- setdiff(A$trees, tt); alln <- c(trn,tt)
    mods <- build_modules(A$MET, trn, tt)
    kr <- build_Krna(alln, trn)
    itr <- seq_along(trn); ite <- length(trn)+1L
    df <- data.frame(garden=factor(A$garden[alln]), batch=factor(A$batch[alln]))
    MM <- model.matrix(~garden+batch, df)
    out <- lapply(seq_len(mods$M), function(m){
      y <- mods$ytr[,m]
      dtr <- cbind(df[itr,,drop=FALSE], y=y)
      pgb <- predict(lm(y~garden+batch, dtr), newdata=df[ite,,drop=FALSE])
      pgg <- w2_gblup(y, MM[itr,,drop=FALSE], MM[ite,,drop=FALSE],
                      kr$K[itr,itr], kr$K[ite,itr,drop=FALSE])
      data.frame(tree=tt, garden=A$garden[tt], module=m,
                 y_obs=mods$yte[1,m], p_gb=pgb, p_gg=pgg)
    })
    do.call(rbind,out)
  }, mc.cores=8)
  D <- do.call(rbind,res)
  sapply(1:10, function(m){
    d <- D[D$module==m,]
    rg <- sapply(split(d,d$garden), function(x) if(sd(x$p_gg)>1e-12) cor(x$y_obs,x$p_gg) else NA)
    rb <- sapply(split(d,d$garden), function(x) if(sd(x$p_gb)>1e-12) cor(x$y_obs,x$p_gb) else NA)
    fz(rg)-fz(rb)
  })
}
perm_within_garden <- function(seed){
  set.seed(seed)
  tr28 <- meta$tree[meta$n_met_main>0]
  mp <- setNames(tr28, tr28)
  for (g in unique(meta$garden[match(tr28,meta$tree)])){
    tg <- tr28[meta$garden[match(tr28,meta$tree)]==g]
    mp[tg] <- sample(tg)
  }
  D2 <- DOS0
  D2[, match(tr28, colnames(DOS0))] <- DOS0[, match(unname(mp[tr28]), colnames(DOS0))]
  list(D=D2, moved=sum(mp!=names(mp)))
}
cat("[W2探针] 阳性对照（不置换）：\n")
dr0 <- run_e2(DOS0)
w0 <- wilcox.test(dr0, exact=TRUE)$p.value
cat(sprintf("  median_dr=%+.4f p=%.4g（应≈+0.46/0.002 量级）\n", median(dr0), w0))
# [C3 2026-09-04 MG2] 阳性对照 dr0 全精度落盘。理由（PV 判定 2）：距阈值最近的置换值
#   0.46207917 仅低 3.2e-5，而脚本原先只以 %.4f 打印、从未落盘 ⇒ 23/24 的计数边界
#   无法由已落盘产物判定。此处按 17 位有效数字写出每模块 Δr 与 median。
write.table(data.frame(module = seq_along(dr0), dr = sprintf("%.17g", dr0)),
            file.path(OUTD, "perm200_dr0.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
writeLines(c(sprintf("median_dr0\t%.17g", median(dr0)),
             sprintf("wilcox_p\t%.17g", w0),
             sprintf("n_module\t%d", length(dr0))),
           file.path(OUTD, "perm200_dr0_median.tsv"))
cat(sprintf("  [C3] dr0 全精度已落盘: median=%.17g\n", median(dr0)))
cat("[W2探针] 园内基因型置换 ×5：\n")
set.seed(20260903); NPERM <- as.integer(Sys.getenv("NPERM","200")); seeds <- sample(1e6,NPERM)
tab <- data.frame()
for (s in seeds){
  pg <- perm_within_garden(s)
  dr <- run_e2(pg$D)
  w <- wilcox.test(dr, exact=TRUE)$p.value
  tab <- rbind(tab, data.frame(seed=s, moved=pg$moved, median_dr=median(dr), p=w))
  cat(sprintf("  seed=%d moved=%d/28 median_dr=%+.4f p=%.4g\n", s, pg$moved, median(dr), w))
}
write.table(tab, file.path(OUTD, "perm200_result.tsv"), sep="\t", quote=FALSE, row.names=FALSE)
verdict <- if (median(dr0)>0.3 && w0<0.05 && all(tab$p>0.05 | abs(tab$median_dr)<0.1))
  "PASS：置换后增益塌缩，未见泄漏证据" else "FAIL 或需人工判读"
cat("[W2探针判定]", verdict, "\n")
