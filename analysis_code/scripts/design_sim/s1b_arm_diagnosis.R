#!/usr/bin/env Rscript
# D1 阶段 1b：B-PW 超容差的归因诊断 —— 「实现臂差异」 vs 「实现错误」
# 方法：在 **完全相同的模拟数据集** 上同时跑 sommer 臂与 directREML 臂（配对），
#       共同标尺 = 本任务的 REML 对数似然（已过等价性硬门，与 P3 冻结 reml_ll 一致到 5e-10）。
# 数据生成逐字复刻 S4 power_sim_25_realK.R（同 seed 20260829、同 vs 顺序、同设计文件）。
suppressMessages({library(sommer); library(parallel); library(jsonlite)})
D <- file.path(Sys.getenv("DATA_DIR", "."), "project/_analysis/31_design_requirement_sim_20260904")
source(file.path(D,"scripts/d1_core.R")); source(file.path(D,"scripts/d1_power.R"))
args <- commandArgs(trailingOnly=TRUE)
NCORES <- if(length(args)>=1) as.integer(args[1]) else 32
NREP   <- if(length(args)>=2) as.integer(args[2]) else 500

S4BASE <- file.path(Sys.getenv("DATA_DIR", "."), "analysis/m2_task2.5")   # S4 原脚本读取的路径（冻结）
Kf  <- read.delim(file.path(S4BASE,"K_consensus_71.tsv"), row.names=1, check.names=FALSE)
K71 <- as.matrix(Kf); stopifnot(nrow(K71)==71)
des <- read.delim(file.path(S4BASE,"design_rhizo90.tsv"))
stopifnot(nrow(des)==90, length(unique(des$tree))==70, length(unique(des$garden))==6)
trees <- sort(unique(des$tree)); K <- K71[trees,trees]
K <- K/mean(diag(K)); K <- K + diag(70)*1e-6
E <- eigen(K, symmetric=TRUE); L <- E$vectors %*% diag(sqrt(pmax(E$values,0)))
des$tree <- factor(des$tree, levels=trees); des$garden <- factor(des$garden)
ti <- as.integer(des$tree); gi <- as.integer(des$garden)
Z <- matrix(0,90,70); Z[cbind(1:90,ti)] <- 1
X <- model.matrix(~garden, des)
F <- make_fast(K, Z, X)

## ---- 逐字复刻 S4 的数据生成顺序 ----
vs <- c(0.1, 0.3, 0.5)
set.seed(20260829)
DATA <- list(); k <- 0
for (v in vs) { s2t <- (1-v)/2; s2e <- (1-v)/2
  for (r in seq_len(NREP)) {
    b <- rnorm(6,0,1); u <- sqrt(v)*as.vector(L %*% rnorm(70))
    tt <- rnorm(70,0,sqrt(s2t)); e <- rnorm(90,0,sqrt(s2e))
    k <- k+1; DATA[[k]] <- list(v=v, r=r, y=b[gi]+u[ti]+tt[ti]+e)
  } }
cat(sprintf("[数据] %d 个数据集（S4 同 seed 同顺序）\n", length(DATA)))

one <- function(j) {
  d <- DATA[[j]]; y <- d$y
  ## --- sommer 臂（逐字复刻 S4 调用） ---
  dat <- data.frame(y=y, garden=des$garden, id=des$tree, tree2=des$tree)
  fit <- tryCatch(suppressWarnings(mmer(y ~ garden, random = ~ vsr(id, Gu=K) + vsr(tree2),
                   rcov=~units, data=dat, verbose=FALSE, dateWarning=FALSE)),
                  error=function(e) NULL)
  sv <- rep(NA_real_,3); sse <- NA_real_; sdet <- NA; sfail <- TRUE
  if (!is.null(fit)) {
    vc <- summary(fit)$varcomp; rn <- rownames(vc)
    iu <- grep("^u:id",rn); it <- grep("^u:tree2",rn); ie <- grep("^units",rn)
    if (length(iu)==1 && length(it)==1 && length(ie)==1) {
      sv <- c(vc[iu,"VarComp"], vc[it,"VarComp"], vc[ie,"VarComp"])
      sse <- vc[iu,"VarCompSE"]; sdet <- (sv[1]-1.96*sse > 0); sfail <- FALSE
    } }
  ## --- directREML 臂 ---
  py <- F$prep_y(y); ff <- fit_full(F, py)
  dv <- rep(NA_real_,3); dse <- NA_real_; ddet <- NA
  if (!is.null(ff)) { dv <- ff$v; s <- se_and_ci(F, py, dv)
    dse <- s$se_u
    ddet <- isTRUE(!is.na(dse) && (dv[1]-1.96*dse>0) && (dv[1] > EDGE_DETECT*sum(dv))) }
  ## --- 共同标尺：同一 REML 似然在两臂估计点上的取值 ---
  ll_s <- if (sfail) NA_real_ else F$ll(py, max(sv[1],1e-12), max(sv[2],1e-12), max(sv[3],1e-12))
  ll_d <- if (is.null(ff)) NA_real_ else ff$ll
  data.frame(v_true=d$v, rep=d$r,
    sommer_fail=sfail, Vu_s=sv[1], Vt_s=sv[2], Ve_s=sv[3], SE_s=sse, detect_s=sdet, ll_s=ll_s,
    Vu_d=dv[1], Vt_d=dv[2], Ve_d=dv[3], SE_d=dse, detect_d=ddet, ll_d=ll_d)
}
t0 <- Sys.time()
res <- do.call(rbind, mclapply(seq_along(DATA), one, mc.cores=NCORES, mc.preschedule=FALSE))
cat(sprintf("[计算] %.1f s\n", as.numeric(difftime(Sys.time(),t0,units="secs"))))
write.table(res, file.path(D,"out/s1b_arm_paired.tsv"), sep="\t", quote=FALSE, row.names=FALSE)

S4TGT <- c("0.1"=0.048,"0.3"=0.164,"0.5"=0.410)
tab <- do.call(rbind, lapply(vs, function(v){
  d <- res[res$v_true==v,]
  ds <- d[!d$sommer_fail,]; dd <- d[!is.na(d$detect_d),]
  cmp <- d[!d$sommer_fail & !is.na(d$ll_d) & !is.na(d$ll_s),]
  better_d <- sum(cmp$ll_d > cmp$ll_s + 0.05); better_s <- sum(cmp$ll_s > cmp$ll_d + 0.05)
  disc <- cmp[!is.na(cmp$detect_s) & !is.na(cmp$detect_d) & cmp$detect_s != cmp$detect_d,]
  data.frame(v_true=v, n=nrow(d),
    sommer_fail=sum(d$sommer_fail),
    power_sommer=mean(ds$detect_s, na.rm=TRUE), S4_target=S4TGT[[as.character(v)]],
    power_direct=mean(dd$detect_d, na.rm=TRUE),
    n_ll_direct_better=better_d, n_ll_sommer_better=better_s, n_ll_compared=nrow(cmp),
    max_ll_gap_sommer_over_direct=if(nrow(cmp)) max(cmp$ll_s-cmp$ll_d) else NA,
    n_discordant=nrow(disc),
    disc_direct_has_better_ll=if(nrow(disc)) sum(disc$ll_d > disc$ll_s + 0.05) else 0,
    median_SE_ratio_s_over_d=median(ds$SE_s/ds$SE_d, na.rm=TRUE),
    median_Vu_s=median(ds$Vu_s,na.rm=TRUE), median_Vu_d=median(dd$Vu_d,na.rm=TRUE))
}))
print(tab, row.names=FALSE)
write.table(tab, file.path(D,"out/s1b_arm_diagnosis.tsv"), sep="\t", quote=FALSE, row.names=FALSE)
sm <- list(task="D1 1b：B-PW 超容差归因（配对同数据两臂）",
  node=as.character(Sys.info()["nodename"]), R=R.version.string,
  sommer=as.character(packageVersion("sommer")), seed_data=20260829, nrep=NREP,
  time_cst=format(Sys.time(), tz="Asia/Shanghai","%F %T CST"),
  rows=lapply(seq_len(nrow(tab)), function(i) as.list(tab[i,])))
writeLines(toJSON(sm, auto_unbox=TRUE, pretty=TRUE, digits=6), file.path(D,"out/s1b_arm_diagnosis.json"))
cat("[代码统计|可信] 配对诊断完成\n")
