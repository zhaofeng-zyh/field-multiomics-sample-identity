#!/usr/bin/env Rscript
# D1 阶段 1：基线复现门 B-R2 / B-PW / B-Y9。任一不过 → 写 STOP 标记并退出 1。
# 判据与容差全部照录 _frozen/PREREG_D1_设计要求模拟_v1.md
D <- file.path(Sys.getenv("DATA_DIR", "."), "project/_analysis/31_design_requirement_sim_20260904")
source(file.path(D,"scripts/d1_core.R")); source(file.path(D,"scripts/d1_power.R"))
suppressMessages(library(jsonlite))
stopifnot(R.version.string == "R version 4.6.1 (2026-06-24)")
args <- commandArgs(trailingOnly=TRUE)
NCORES <- if (length(args)>=1) as.integer(args[1]) else 32
NREP   <- if (length(args)>=2) as.integer(args[2]) else 500
NBOOT  <- if (length(args)>=3) as.integer(args[3]) else 500
SEED   <- 20260904

BASE <- file.path(Sys.getenv("DATA_DIR", "."), "project/_analysis/15_M1M2_run_20260828/out")
P3   <- file.path(Sys.getenv("DATA_DIR", "."), "project/_analysis/23_P3_3.1_3.2_20260902")
IN <- c(K   = file.path(BASE,"K_consensus_71.tsv"),
        TG  = file.path(BASE,"tree_garden71.tsv"),
        DES = file.path(P3,"out/design90_with_batch.tsv"),
        FE  = file.path(P3,"out/features_90.tsv"),
        MET = file.path(P3,"out/features_meta.tsv"))
sha <- sapply(IN, function(p) system(sprintf("sha256sum '%s'", p), intern=TRUE))
sha <- sub(" .*","",sha)
stopifnot(sha[["K"]]  == "7084f41c8a7e79324d1191bc3fee98bb60e1e8ab4870cfa05e2736dc77035ee9")
stopifnot(sha[["TG"]] == "f435855e52a0cd8ac88a260a39bc11165f2329cb3deda8abdc60507aa37dcacb")
cat("[输入 sha256 断言通过]\n")

K71 <- as.matrix(read.delim(IN[["K"]], row.names=1, check.names=FALSE))
tg  <- read.delim(IN[["TG"]]); rownames(tg) <- tg$tree
g71 <- as.character(tg[rownames(K71),"garden"])
des <- read.delim(IN[["DES"]])
trees <- sort(unique(des$tree)); stopifnot(length(trees)==70)

## ================= B-R2 =================
m <- weighted_R2_top5(K71, g71)
b_r2 <- list(observed=round(m$R2w,4), target=0.8087, delta=round(m$R2w-0.8087,6),
             PC1_R2=round(m$PC1_R2,4), R2w_adj=round(m$R2w_adj,4),
             tier=tier_of(m$R2w), pass = abs(m$R2w-0.8087) <= 1e-3)
cat(sprintf("[B-R2] R2w=%.4f (目标 0.8087, |Δ|=%.6f)  PC1=%.4f  adj=%.4f  -> %s\n",
            m$R2w, abs(m$R2w-0.8087), m$PC1_R2, m$R2w_adj, if(b_r2$pass)"PASS" else "FAIL"))

## ================= 基线设计对象 =================
K <- K71[trees,trees]; K <- K/mean(diag(K)); K <- K + diag(70)*1e-6
des$id <- factor(des$tree, levels=trees); ti <- as.integer(des$id)
gi <- as.integer(factor(des$garden))
Z  <- matrix(0,90,70); Z[cbind(1:90,ti)] <- 1
Xg  <- model.matrix(~factor(garden), des)                    # S4 基线：仅园
Xgb <- model.matrix(~factor(garden)+factor(batch), des)      # P3 主分析：园+批次
Fg  <- make_fast(K, Z, Xg); Fgb <- make_fast(K, Z, Xgb)

## ================= B-PW =================
S4 <- c("0.1"=0.048, "0.3"=0.164, "0.5"=0.410)
pw_rows <- list(); pw_per <- list()
for (v in c(0.1,0.3,0.5)) {
  r <- sim_power(Fg, gi, ti, v, NREP, seed=SEED, G=6, ncores=NCORES)
  s <- summarize_power(r); s$target_S4 <- S4[[as.character(v)]]
  s$delta <- s$power_wald - s$target_S4
  s$pass  <- abs(s$delta) <= 0.06
  pw_rows[[length(pw_rows)+1]] <- s; pw_per[[length(pw_per)+1]] <- r
  cat(sprintf("[B-PW] v=%.2f power_wald=%.3f [%.3f,%.3f]  S4=%.3f Δ=%+.3f  power_lrt=%.3f edge_u=%.3f y9=%.3f -> %s\n",
     v, s$power_wald, s$power_wald_lo, s$power_wald_up, s$target_S4, s$delta,
     s$power_lrt, s$edge_u_rate, s$y9_rate, if(s$pass)"PASS" else "FAIL"))
}
pw <- do.call(rbind, pw_rows)
write.table(do.call(rbind,pw_per), file.path(D,"out/s1_baseline_power_perrep.tsv"),
            sep="\t", quote=FALSE, row.names=FALSE)

## ================= B-Y9（真实 90 观测数据） =================
fe   <- read.delim(IN[["FE"]], check.names=FALSE)
meta <- read.delim(IN[["MET"]])
fn   <- meta$feature; stopifnot(all(fn %in% colnames(fe)))
cat(sprintf("[B-Y9] n_features=%d  families=%s\n", length(fn), paste(table(meta$family), names(table(meta$family)), collapse=" ")))
run1 <- function(i) {
  y  <- scale(fe[[fn[i]]])[,1]
  py <- Fgb$prep_y(y)
  ff <- fit_full(Fgb, py)
  if (is.null(ff)) return(data.frame(feature=fn[i], family=meta$family[i], ok=FALSE,
     Vu=NA,Vt=NA,Ve=NA,prop=NA,edge_u=NA, ci_lo_b=NA,ci_hi_b=NA,w_boot=NA,uninf_boot=NA,
     ci_lo_d=NA,ci_hi_d=NA,w_delta=NA,uninf_delta=NA, boot_n_ok=0))
  v <- ff$v; tot <- sum(v)
  sd_ <- se_and_ci(Fgb, py, v)
  # 参数自举（照录 P3：GLS 固定部 + 三分量重抽 + 同起点重拟合）
  a <- v[1]*Fgb$d + v[2]
  Mm <- Fgb$C/v[3]; diag(Mm) <- diag(Mm) + 1/a; R <- chol(Mm)
  Sv <- backsolve(R, backsolve(R, cbind(Fgb$ZsX, py$Zsy), transpose=TRUE))
  Gm <- crossprod(cbind(Fgb$ZsX, py$Zsy), Sv); p <- Fgb$p
  XtViX <- (Fgb$XtX - Gm[1:p,1:p,drop=FALSE]/v[3])/v[3]
  XtViy <- (py$Xty  - Gm[1:p,p+1]/v[3])/v[3]
  beta  <- solve(XtViX, XtViy); Xb <- as.vector(Xgb %*% beta)
  set.seed(30000000+i)
  bp <- rep(NA_real_, NBOOT)
  for (r in 1:NBOOT) {
    g  <- sqrt(v[1]) * as.vector(Fgb$L %*% rnorm(70))
    tt <- rnorm(70,0,sqrt(v[2])); e <- rnorm(90,0,sqrt(v[3]))
    ys <- Xb + g[ti] + tt[ti] + e
    fb <- fit_full(Fgb, Fgb$prep_y(ys), starts=list(v, c(.1,.1,.5)))
    if (!is.null(fb)) bp[r] <- fb$v[1]/sum(fb$v)
  }
  okb <- bp[!is.na(bp)]; qb <- if (length(okb)>=100) quantile(okb,c(.025,.975),names=FALSE) else c(NA,NA)
  data.frame(feature=fn[i], family=meta$family[i], ok=TRUE, Vu=v[1], Vt=v[2], Ve=v[3],
    prop=v[1]/tot, edge_u=v[1] < EDGE_FRAC*tot,
    ci_lo_b=qb[1], ci_hi_b=qb[2], w_boot=qb[2]-qb[1], uninf_boot=(qb[2]-qb[1]) > UNINF_WIDTH,
    ci_lo_d=sd_$ci_lo, ci_hi_d=sd_$ci_hi, w_delta=sd_$ci_width,
    uninf_delta=is.na(sd_$ci_width) || sd_$ci_width > UNINF_WIDTH, boot_n_ok=length(okb))
}
t0 <- Sys.time()
y9 <- do.call(rbind, mclapply(seq_along(fn), run1, mc.cores=NCORES, mc.preschedule=FALSE))
cat(sprintf("[B-Y9] %d 特征 × %d 自举 用时 %.1f s\n", nrow(y9), NBOOT,
            as.numeric(difftime(Sys.time(),t0,units="secs"))))
y9$Y9_boot  <- (!y9$ok) | y9$edge_u | y9$uninf_boot
y9$Y9_delta <- (!y9$ok) | y9$edge_u | y9$uninf_delta
write.table(y9, file.path(D,"out/s1_baseline_Y9_realdata.tsv"), sep="\t", quote=FALSE, row.names=FALSE)
TGT <- c(diversity=0.5, genus_clr=0.5287, pcoa=0.800)
y9tab <- do.call(rbind, lapply(sort(unique(y9$family)), function(f){
  d <- y9[y9$family==f,]
  data.frame(family=f, n=nrow(d), edge_u=sum(d$edge_u), uninf_boot=sum(d$uninf_boot),
    Y9_boot=mean(d$Y9_boot), Y9_delta=mean(d$Y9_delta), target_P3=TGT[[f]],
    delta_boot=mean(d$Y9_boot)-TGT[[f]],
    tol=if(f=="genus_clr") 0.05 else 0.10,
    pass=abs(mean(d$Y9_boot)-TGT[[f]]) <= (if(f=="genus_clr") 0.05 else 0.10),
    median_w_boot=median(d$w_boot,na.rm=TRUE), median_w_delta=median(d$w_delta,na.rm=TRUE))
}))
print(y9tab, row.names=FALSE)
write.table(y9tab, file.path(D,"out/s1_baseline_Y9_summary.tsv"), sep="\t", quote=FALSE, row.names=FALSE)
write.table(pw, file.path(D,"out/s1_baseline_power.tsv"), sep="\t", quote=FALSE, row.names=FALSE)

## ================= 汇总门 =================
PASS <- b_r2$pass && all(pw$pass) && all(y9tab$pass[y9tab$family %in% c("genus_clr","pcoa")])
sm <- list(task="D1 阶段1 基线复现门",
  prereg_sha256="a90ef290c089ebc8f07ed2d349acc18558ad4409b9de3d1b2c6bc4288d377456",
  node=as.character(Sys.info()["nodename"]), R=R.version.string,
  lme4=as.character(packageVersion("lme4")), sommer=as.character(packageVersion("sommer")),
  Matrix=as.character(packageVersion("Matrix")), MASS=as.character(packageVersion("MASS")),
  seed=SEED, nrep=NREP, nboot=NBOOT, ncores=NCORES,
  time_cst=format(Sys.time(), tz="Asia/Shanghai", "%F %T CST"),
  input_sha256=as.list(sha), B_R2=b_r2,
  B_PW=lapply(seq_len(nrow(pw)), function(i) as.list(pw[i,])),
  B_Y9=lapply(seq_len(nrow(y9tab)), function(i) as.list(y9tab[i,])),
  boot_vs_delta=list(note="设计模拟只能用 delta 法 CI（大 nt 下自举不可负担），此处给出与自举的实测差",
    spearman_width=cor(y9$w_boot, y9$w_delta, method="spearman", use="complete.obs"),
    median_width_ratio=median(y9$w_delta/y9$w_boot, na.rm=TRUE),
    Y9_agree_rate=mean(y9$Y9_boot == y9$Y9_delta)),
  GATE=if (PASS) "PASS" else "FAIL")
writeLines(toJSON(sm, auto_unbox=TRUE, pretty=TRUE, digits=6), file.path(D,"out/s1_baseline_summary.json"))
cat(sprintf("\n[代码统计|可信] 基线门总判: %s  (B-R2 %s / B-PW %s / B-Y9 %s)\n", sm$GATE,
  b_r2$pass, all(pw$pass), all(y9tab$pass[y9tab$family %in% c("genus_clr","pcoa")])))
cat(sprintf("delta vs boot 宽度 spearman=%.3f  中位宽度比=%.3f  Y9 一致率=%.3f\n",
  sm$boot_vs_delta$spearman_width, sm$boot_vs_delta$median_width_ratio, sm$boot_vs_delta$Y9_agree_rate))
if (!PASS) { writeLines("STOP", file.path(D,"out/STOP_BASELINE_FAILED")); quit(status=1) }
