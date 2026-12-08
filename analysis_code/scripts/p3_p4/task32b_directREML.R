#!/usr/bin/Rscript
# 3.2 补充臂：直接 REML 似然计算（自实现，可复算）——修复 sommer null/部分 full 拟合发散导致的 LRT 失效
# 模型不变（冻结）：y = 园+批次固定 + g(K) + t(iid 树) + e。三方差参数 L-BFGS-B 多起点最大化 REML。
# 验证设计：①null 臂 (Vt,Ve) 与 lme4 逐特征对照 ②sane 子集上 direct l_full 与 sommer 估计处 lR 对照
# seed：direct 自举 set.seed(30000000+i)；节点/版本记 summary
suppressMessages({library(parallel); library(lme4)})
stopifnot(R.version.string == "R version 4.6.1 (2026-06-24)")

args <- commandArgs(trailingOnly=TRUE)  # <ncores> <nboot>
ncores <- as.integer(args[1]); nboot <- as.integer(args[2])
P <- file.path(Sys.getenv("DATA_DIR", "."), "project/_analysis/23_P3_3.1_3.2_20260902")
K71 <- as.matrix(read.delim(file.path(Sys.getenv("DATA_DIR", "."), "project/_analysis/15_M1M2_run_20260828/out/K_consensus_71.tsv"), row.names=1, check.names=FALSE))
des <- read.delim(file.path(P,"out/design90_with_batch.tsv"))
fe  <- read.delim(file.path(P,"out/features_90.tsv"), check.names=FALSE)
meta<- read.delim(file.path(P,"out/features_meta.tsv"))
somm<- read.delim(file.path(P,"out/varcomp_main_90obs.tsv"))
trees <- sort(unique(des$tree)); stopifnot(length(trees)==70)
K <- K71[trees,trees]; K <- K/mean(diag(K)); K <- K + diag(70)*1e-6
E <- eigen(K, symmetric=TRUE); L70 <- E$vectors %*% diag(sqrt(pmax(E$values,0)))
des$id <- factor(des$tree, levels=trees); ti <- as.integer(des$id)
Z <- matrix(0, 90, 70); Z[cbind(1:90, ti)] <- 1
ZKZ <- Z %*% K %*% t(Z); ZZ <- Z %*% t(Z); I90 <- diag(90)
X <- model.matrix(~factor(garden)+factor(batch), des); p <- ncol(X); stopifnot(qr(X)$rank==p)

reml_ll <- function(y, Vu, Vt, Ve){
  V <- Vu*ZKZ + Vt*ZZ + Ve*I90
  ch <- tryCatch(chol(V), error=function(e) NULL); if (is.null(ch)) return(-1e10)
  logdetV <- 2*sum(log(diag(ch)))
  Vi <- chol2inv(ch)
  XtVi <- crossprod(X, Vi)          # p×n
  W <- XtVi %*% X
  chW <- tryCatch(chol(W), error=function(e) NULL); if (is.null(chW)) return(-1e10)
  logdetW <- 2*sum(log(diag(chW)))
  Viy <- Vi %*% y
  b <- chol2inv(chW) %*% (XtVi %*% y)
  yPy <- sum(y*Viy) - sum((crossprod(X,Viy))*b)
  -0.5*(logdetV + logdetW + yPy)
}
optfull <- function(y, starts){
  best <- NULL
  for (s in starts) {
    o <- tryCatch(optim(log(pmax(s,1e-8)), function(lp){-reml_ll(y, exp(lp[1]),exp(lp[2]),exp(lp[3]))},
          method="L-BFGS-B", lower=log(1e-8), upper=log(50)), error=function(e) NULL)
    if (!is.null(o) && (is.null(best) || o$value < best$value)) best <- o
  }
  if (is.null(best)) return(NULL)
  list(v=exp(best$par), ll=-best$value)
}
optnull <- function(y, starts){
  best <- NULL
  for (s in starts) {
    o <- tryCatch(optim(log(pmax(s,1e-8)), function(lp){-reml_ll(y, 0, exp(lp[1]),exp(lp[2]))},
          method="L-BFGS-B", lower=log(1e-8), upper=log(50)), error=function(e) NULL)
    if (!is.null(o) && (is.null(best) || o$value < best$value)) best <- o
  }
  if (is.null(best)) return(NULL)
  list(v=exp(best$par), ll=-best$value)
}
feat_names <- meta$feature
run1 <- function(i){
  fn <- feat_names[i]; y <- scale(fe[[fn]])[,1]
  sr <- somm[somm$feature==fn,]
  st_f <- list(c(.1,.1,.5), c(.4,.05,.2))
  if (nrow(sr)==1 && !is.na(sr$Vu) && all(c(sr$Vu,sr$Vt,sr$Ve)>=0) && all(c(sr$Vu,sr$Vt,sr$Ve)<10))
    st_f <- c(st_f, list(c(max(sr$Vu,1e-6), max(sr$Vt,1e-6), max(sr$Ve,1e-6))))
  ff <- optfull(y, st_f); nl <- optnull(y, list(c(.1,.5), c(.3,.2)))
  out <- data.frame(feature=fn, family=meta$family[meta$feature==fn], ok=FALSE,
      Vu=NA,Vt=NA,Ve=NA,prop_g=NA, ll_full=NA, ll_null=NA, LRT_D=NA, p_LRT=NA,
      vt_null=NA, ve_null=NA, vt_lme4=NA, ve_lme4=NA, ll_at_sommer=NA, sommer_ll_gap=NA,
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
  if (nrow(sr)==1 && !is.na(sr$Vu)) {
    out$ll_at_sommer <- reml_ll(y, max(sr$Vu,0), max(sr$Vt,0), max(sr$Ve,0))
    out$sommer_ll_gap <- ff$ll - out$ll_at_sommer   # ≥0-数值容差；大=该 sommer 拟合次优
  }
  set.seed(30000000+i)
  b <- rep(NA_real_, nboot)
  Xb <- as.vector(X %*% qr.solve(crossprod(X), crossprod(X, y)))  # 起点用 OLS 固定效应（模拟均值仅需近似固定部）
  # 更准确：GLS 固定效应
  {V <- v[1]*ZKZ + v[2]*ZZ + v[3]*I90; Vi <- chol2inv(chol(V)); W <- crossprod(X,Vi)%*%X
   beta <- chol2inv(chol(W)) %*% (crossprod(X,Vi)%*%y); Xb <- as.vector(X%*%beta)}
  for (r in seq_len(nboot)) {
    g <- sqrt(v[1]) * as.vector(L70 %*% rnorm(70)); tt <- rnorm(70,0,sqrt(v[2])); e <- rnorm(90,0,sqrt(v[3]))
    ys <- Xb + g[ti] + tt[ti] + e
    fb <- optfull(ys, list(v, c(.1,.1,.5)))
    if (!is.null(fb)) b[r] <- fb$v[1]/sum(fb$v)
  }
  okb <- b[!is.na(b)]; out$boot_n_ok <- length(okb)
  if (length(okb) >= 100) {
    q <- quantile(okb, c(.025,.975), names=FALSE)
    out$ci_lo <- q[1]; out$ci_hi <- q[2]; out$ci_width <- q[2]-q[1]; out$uninformative <- (q[2]-q[1]) > 0.6
  }
  out
}
res <- do.call(rbind, mclapply(seq_along(feat_names), run1, mc.cores=ncores, mc.preschedule=FALSE))
res$q_BH_family <- NA_real_
for (f in unique(res$family)) { m <- res$family==f & !is.na(res$p_LRT); res$q_BH_family[m] <- p.adjust(res$p_LRT[m], "BH") }
write.table(res, file.path(P,"out/varcomp_directREML_arm.tsv"), sep="\t", quote=FALSE, row.names=FALSE)
ok <- res[res$ok,]
sane <- ok[!is.na(ok$sommer_ll_gap) & abs(ok$sommer_ll_gap) < 0.05,]
sm <- list(node=as.character(Sys.info()["nodename"]), R=R.version.string,
  lme4=as.character(packageVersion("lme4")), seed_scheme="boot set.seed(30000000+i)",
  time_cst=format(Sys.time(), tz="Asia/Shanghai","%F %T CST"),
  n_features=nrow(res), n_ok=nrow(ok),
  lme4_null_max_absdiff_Vt=max(abs(ok$vt_null-ok$vt_lme4), na.rm=TRUE),
  lme4_null_max_absdiff_Ve=max(abs(ok$ve_null-ok$ve_lme4), na.rm=TRUE),
  n_edge_u=sum(ok$edge_u), n_edge_t=sum(ok$edge_t), n_uninformative=sum(ok$uninformative,na.rm=TRUE),
  q05_by_family=as.list(tapply(res$q_BH_family<0.05, res$family, sum, na.rm=TRUE)),
  n_sommer_agree_ll=nrow(sane),
  median_prop_g_by_family=as.list(tapply(ok$prop_g, ok$family, median)))
writeLines(jsonlite::toJSON(sm, auto_unbox=TRUE, pretty=TRUE, digits=6), file.path(P,"out/varcomp_directREML_summary.json"))
cat(sprintf("[代码统计|可信] direct REML 臂：%d/%d 特征拟合成功；贴边(g) %d 无信息 %d；q<0.05=%s；与sommer似然一致(|gap|<0.05) %d\n",
  nrow(ok), nrow(res), sum(ok$edge_u), sum(ok$uninformative,na.rm=TRUE),
  paste(names(sm$q05_by_family), unlist(sm$q05_by_family), sep=":", collapse=" "), nrow(sane)))
