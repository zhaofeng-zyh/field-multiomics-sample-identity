#!/usr/bin/Rscript
# 模型（冻结不变）：y = μ + 园 + 批次 + g(K) + t(iid树) + e；REML 三方差参数 L-BFGS-B 多起点
# 与 P3 task32b_directREML.R 同一实现口径；lme4 null 对照列保留为验证臂
suppressMessages({library(parallel); library(lme4)})
stopifnot(R.version.string == "R version 4.6.1 (2026-06-24)")
a <- commandArgs(TRUE)  # features meta design out_tsv seed_offset ncores nboot
FE<-a[1]; ME<-a[2]; DE<-a[3]; OUTF<-a[4]
SOFF<-as.integer(a[5]); NC<-as.integer(a[6]); NB<-as.integer(a[7])
K71 <- as.matrix(read.delim(file.path(Sys.getenv("DATA_DIR", "."), "project/_analysis/15_M1M2_run_20260828/out/K_consensus_71.tsv"), row.names=1, check.names=FALSE))
des <- read.delim(DE); fe <- read.delim(FE, check.names=FALSE); meta <- read.delim(ME)
trees <- sort(unique(des$tree)); nt <- length(trees); nobs <- nrow(des)
K <- K71[trees,trees]; K <- K/mean(diag(K)); K <- K + diag(nt)*1e-6
E <- eigen(K, symmetric=TRUE); Lt <- E$vectors %*% diag(sqrt(pmax(E$values,0)))
ti <- as.integer(factor(des$tree, levels=trees))
Z <- matrix(0, nobs, nt); Z[cbind(1:nobs, ti)] <- 1
ZKZ <- Z %*% K %*% t(Z); ZZ <- Z %*% t(Z); I0 <- diag(nobs)
X <- model.matrix(~factor(garden)+factor(batch), des); p <- ncol(X); stopifnot(qr(X)$rank==p)
stopifnot(identical(as.character(fe$sample), as.character(des$sample)))

reml_ll <- function(y, Vu, Vt, Ve){
  V <- Vu*ZKZ + Vt*ZZ + Ve*I0
  ch <- tryCatch(chol(V), error=function(e) NULL); if (is.null(ch)) return(-1e10)
  Vi <- chol2inv(ch); XtVi <- crossprod(X, Vi); W <- XtVi %*% X
  chW <- tryCatch(chol(W), error=function(e) NULL); if (is.null(chW)) return(-1e10)
  Viy <- Vi %*% y; b <- chol2inv(chW) %*% (XtVi %*% y)
  yPy <- sum(y*Viy) - sum((crossprod(X,Viy))*b)
  -0.5*(2*sum(log(diag(ch))) + 2*sum(log(diag(chW))) + yPy)
}
optv <- function(y, starts, null=FALSE){
  best <- NULL
  for (s in starts) {
    fn <- if (null) function(lp){-reml_ll(y, 0, exp(lp[1]),exp(lp[2]))} else function(lp){-reml_ll(y, exp(lp[1]),exp(lp[2]),exp(lp[3]))}
    o <- tryCatch(optim(log(pmax(s,1e-8)), fn, method="L-BFGS-B", lower=log(1e-8), upper=log(50)), error=function(e) NULL)
    if (!is.null(o) && (is.null(best) || o$value < best$value)) best <- o
  }
  if (is.null(best)) return(NULL)
  list(v=exp(best$par), ll=-best$value)
}
feat_names <- meta$feature
run1 <- function(i){
  fn <- feat_names[i]; y <- scale(fe[[fn]])[,1]
  ff <- optv(y, list(c(.1,.1,.5), c(.4,.05,.2), c(.05,.4,.3), c(.3,.3,.3)))
  nl <- optv(y, list(c(.1,.5), c(.3,.2), c(.5,.4)), null=TRUE)
  out <- data.frame(feature=fn, family=meta$family[meta$feature==fn], ok=FALSE,
      Vu=NA,Vt=NA,Ve=NA,prop_g=NA, ll_full=NA, ll_null=NA, LRT_D=NA, p_LRT=NA,
      vt_null=NA, ve_null=NA, vt_lme4=NA, ve_lme4=NA,
      boot_n_ok=NA, ci_lo=NA, ci_hi=NA, ci_width=NA, uninformative=NA, edge_u=NA, edge_t=NA)
  if (is.null(ff) || is.null(nl)) return(out)
  v <- ff$v; tot <- sum(v)
  out$ok <- TRUE; out$Vu <- v[1]; out$Vt <- v[2]; out$Ve <- v[3]; out$prop_g <- v[1]/tot
  out$ll_full <- ff$ll; out$ll_null <- nl$ll; out$vt_null <- nl$v[1]; out$ve_null <- nl$v[2]
  D <- max(0, 2*(ff$ll - nl$ll)); out$LRT_D <- D
  out$p_LRT <- if (D <= 1e-10) 1 else 0.5*pchisq(D, 1, lower.tail=FALSE)
  out$edge_u <- v[1] < 1e-4*tot; out$edge_t <- v[2] < 1e-4*tot
  lm4 <- tryCatch(suppressWarnings(lme4::lmer(y~factor(garden)+factor(batch)+(1|tree), data=cbind(des,y=y), REML=TRUE)), error=function(e) NULL)
  if (!is.null(lm4)) { vc <- as.data.frame(lme4::VarCorr(lm4)); out$vt_lme4 <- vc$vcov[1]; out$ve_lme4 <- vc$vcov[2] }
  {V <- v[1]*ZKZ + v[2]*ZZ + v[3]*I0; Vi <- chol2inv(chol(V)); W <- crossprod(X,Vi)%*%X
   beta <- chol2inv(chol(W)) %*% (crossprod(X,Vi)%*%y); Xb <- as.vector(X%*%beta)}
  set.seed(SOFF+i)
  b <- rep(NA_real_, NB)
  for (r in seq_len(NB)) {
    g <- sqrt(v[1]) * as.vector(Lt %*% rnorm(nt)); tt <- rnorm(nt,0,sqrt(v[2])); e <- rnorm(nobs,0,sqrt(v[3]))
    ys <- Xb + g[ti] + tt[ti] + e
    fb <- optv(ys, list(v, c(.1,.1,.5)))
    if (!is.null(fb)) b[r] <- fb$v[1]/sum(fb$v)
  }
  okb <- b[!is.na(b)]; out$boot_n_ok <- length(okb)
  if (length(okb) >= 100) {
    q <- quantile(okb, c(.025,.975), names=FALSE)
    out$ci_lo <- q[1]; out$ci_hi <- q[2]; out$ci_width <- q[2]-q[1]; out$uninformative <- (q[2]-q[1]) > 0.6
  }
  out
}
res <- do.call(rbind, mclapply(seq_along(feat_names), run1, mc.cores=NC, mc.preschedule=FALSE))
res$q_BH_family <- NA_real_
for (f in unique(res$family)) { m <- res$family==f & !is.na(res$p_LRT); res$q_BH_family[m] <- p.adjust(res$p_LRT[m], "BH") }
write.table(res, OUTF, sep="\t", quote=FALSE, row.names=FALSE)
ok <- res[res$ok,]
cat(sprintf("[代码统计|可信] %s: %d/%d ok; n_obs=%d n_tree=%d; edge_u=%d uninf=%d; q05=%s; lme4 null maxdiff Vt=%.3g Ve=%.3g; seed_off=%d node=%s\n",
  basename(OUTF), nrow(ok), nrow(res), nobs, nt, sum(ok$edge_u), sum(ok$uninformative,na.rm=TRUE),
  paste(names(tapply(res$q_BH_family<0.05,res$family,sum,na.rm=TRUE)), tapply(res$q_BH_family<0.05,res$family,sum,na.rm=TRUE), collapse="/", sep=":"),
  max(abs(ok$vt_null-ok$vt_lme4),na.rm=TRUE), max(abs(ok$ve_null-ok$ve_lme4),na.rm=TRUE),
  SOFF, as.character(Sys.info()["nodename"])))
