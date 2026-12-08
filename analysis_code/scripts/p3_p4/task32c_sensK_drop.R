#!/usr/bin/Rscript
# 引擎 = direct REML（已对 sommer sane 子集与 lme4 双重验证）；n=75 obs / 65 树。
suppressMessages(library(parallel))
stopifnot(R.version.string == "R version 4.6.1 (2026-06-24)")
P <- file.path(Sys.getenv("DATA_DIR", "."), "project/_analysis/23_P3_3.1_3.2_20260902")
K71 <- as.matrix(read.delim(file.path(Sys.getenv("DATA_DIR", "."), "project/_analysis/15_M1M2_run_20260828/out/K_consensus_71.tsv"), row.names=1, check.names=FALSE))
des <- read.delim(file.path(P,"out/design90_with_batch.tsv"))
fe  <- read.delim(file.path(P,"out/features_90.tsv"), check.names=FALSE)
meta<- read.delim(file.path(P,"out/features_meta.tsv"))
keep <- des$garden != "困鹿山"
des <- des[keep,]; stopifnot(nrow(des)==75)
trees <- sort(unique(des$tree)); stopifnot(length(trees)==65)
K <- K71[trees,trees]; K <- K/mean(diag(K)); K <- K + diag(length(trees))*1e-6
des$id <- factor(des$tree, levels=trees); ti <- as.integer(des$id); n <- nrow(des)
Z <- matrix(0, n, length(trees)); Z[cbind(1:n, ti)] <- 1
ZKZ <- Z %*% K %*% t(Z); ZZ <- Z %*% t(Z); In <- diag(n)
X <- model.matrix(~factor(garden)+factor(batch), des); stopifnot(qr(X)$rank==ncol(X))
reml_ll <- function(y, Vu, Vt, Ve){
  V <- Vu*ZKZ + Vt*ZZ + Ve*In
  ch <- tryCatch(chol(V), error=function(e) NULL); if (is.null(ch)) return(-1e10)
  Vi <- chol2inv(ch); XtVi <- crossprod(X, Vi); W <- XtVi %*% X
  chW <- tryCatch(chol(W), error=function(e) NULL); if (is.null(chW)) return(-1e10)
  Viy <- Vi %*% y; b <- chol2inv(chW) %*% (XtVi %*% y)
  yPy <- sum(y*Viy) - sum((crossprod(X,Viy))*b)
  -0.5*(2*sum(log(diag(ch))) + 2*sum(log(diag(chW))) + yPy)
}
optfull <- function(y){
  best <- NULL
  for (s in list(c(.1,.1,.5), c(.4,.05,.2))) {
    o <- tryCatch(optim(log(s), function(lp){-reml_ll(y, exp(lp[1]),exp(lp[2]),exp(lp[3]))},
          method="L-BFGS-B", lower=log(1e-8), upper=log(50)), error=function(e) NULL)
    if (!is.null(o) && (is.null(best) || o$value < best$value)) best <- o
  }
  if (is.null(best)) return(NULL); list(v=exp(best$par), ll=-best$value)
}
res <- do.call(rbind, mclapply(seq_len(nrow(meta)), function(i){
  fn <- meta$feature[i]; y <- scale(fe[[fn]][keep])[,1]
  f <- optfull(y)
  if (is.null(f)) return(data.frame(feature=fn, family=meta$family[i], ok=FALSE, Vu=NA,Vt=NA,Ve=NA,prop_g=NA))
  data.frame(feature=fn, family=meta$family[i], ok=TRUE, Vu=f$v[1], Vt=f$v[2], Ve=f$v[3], prop_g=f$v[1]/sum(f$v))
}, mc.cores=16, mc.preschedule=FALSE))
write.table(res, file.path(P,"out/varcomp_sens_dropK.tsv"), sep="\t", quote=FALSE, row.names=FALSE)
cat(sprintf("[代码统计|可信] dropK 敏感性：%d/%d 拟合成功；prop_g 中位=%.3f\n", sum(res$ok), nrow(res), median(res$prop_g[res$ok],na.rm=TRUE)))
