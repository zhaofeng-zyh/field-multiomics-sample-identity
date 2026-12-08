#!/usr/bin/env Rscript
# D1 阶段 3（Q2）：跨园同基因型重复 vs 园-遗传解耦。
# 主臂生成器 = augment_real_with_shared：局部 71 树块 **原样使用真实 K71**，S=0 时 R2w 精确 = 0.8087，
# 且 b_cross=0 时 PSD 严格成立（相对 Frobenius 投影 = 0）。判据照录冻结 PREREG。
D <- file.path(Sys.getenv("DATA_DIR", "."), "project/_analysis/31_design_requirement_sim_20260904")
source(file.path(D,"scripts/d1_core.R")); source(file.path(D,"scripts/d1_power.R"))
suppressMessages(library(jsonlite))
args <- commandArgs(trailingOnly=TRUE)
NCORES <- if(length(args)>=1) as.integer(args[1]) else 32
B      <- if(length(args)>=2) as.integer(args[2]) else 500
NREP   <- if(length(args)>=3) as.integer(args[3]) else 500
R <- load_real(); DC <- decompose_real(R)
BMEAN <- mean(DC$between_means)

Svals  <- c(0,1,2,3,4,5,6,8,10,12,15,20,25,30)
Gsvals <- c(2,3,4,6)
ARMS <- list(list(tag="clone_b0",     r=1.00, b=0),
             list(tag="clone_bmean",  r=1.00, b=BMEAN),
             list(tag="halfsib_b0",   r=0.25, b=0))
grid <- expand.grid(S=Svals, Gs=Gsvals, arm=seq_along(ARMS))
cells <- mclapply(seq_len(nrow(grid)), function(i){
  S <- grid$S[i]; Gs <- grid$Gs[i]; A <- ARMS[[grid$arm[i]]]
  reps <- if (S==0) 1 else B
  out <- t(sapply(1:reps, function(b){
    a <- augment_real_with_shared(R, DC, S, Gs, A$r, A$b, seed=mkseed(31000+i*10000+b))
    m <- weighted_R2_top5(a$K, a$garden); rr <- R2_all_and_resid(a$K, a$garden)
    c(m$R2w, m$R2w_adj, m$PC1_R2, rr$rho_resid, a$n, a$psd_rel_frob, m$max_R2) }))
  q <- quantile(out[,1], c(.025,.5,.975))
  data.frame(arm=A$tag, r_share=A$r, b_cross=A$b, S=S, Gs=Gs, n_shared_plants=S*Gs,
    n_tree=median(out[,5]), B=reps,
    R2w_lo=q[1], R2w_med=q[2], R2w_up=q[3], R2w_adj_med=median(out[,2]),
    PC1_med=median(out[,3]), maxR2_med=median(out[,7]), rho_resid_med=median(out[,4]),
    psd_rel_frob_max=max(out[,6]),
    p_separable=mean(out[,1]<=THR_SEP_MAIN), p_vif5=mean(out[,1]<THR_VIF5_R2),
    p_sep_strict=mean(out[,7]<=THR_SEP_MAIN), tier_med=tier_of(q[2]),
    tier_strict_med=tier_of(median(out[,7])))
}, mc.cores=NCORES)
res <- do.call(rbind, cells)
write.table(res, file.path(D,"out/q2_shared_genotype_grid.tsv"), sep="\t", quote=FALSE, row.names=FALSE)
cat("[Q2 主臂 clone_b0：R2w 中位（行=S，列=Gs）]\n")
m <- res[res$arm=="clone_b0",]
print(round(reshape(m[,c("S","Gs","R2w_med")], idvar="S", timevar="Gs", direction="wide"),4), row.names=FALSE)
cat("\n[Q2 主臂 clone_b0：97.5% 分位（保守读法）]\n")
print(round(reshape(m[,c("S","Gs","R2w_up")], idvar="S", timevar="Gs", direction="wide"),4), row.names=FALSE)

minimal <- do.call(rbind, lapply(unique(res$arm), function(a){
  d <- res[res$arm==a & res$S>0,]
  pick <- function(col){ ok <- d[d[[col]] <= THR_SEP_MAIN,]
    if (!nrow(ok)) return(data.frame(S=NA,Gs=NA,n_shared_plants=NA,R2w=NA))
    ok <- ok[order(ok$n_shared_plants, ok$S),][1,]
    data.frame(S=ok$S, Gs=ok$Gs, n_shared_plants=ok$n_shared_plants, R2w=ok[[col]]) }
  a1 <- pick("R2w_med"); a2 <- pick("R2w_up"); a3 <- pick("maxR2_med")
  data.frame(arm=a, crit="加权读法_中位", S=a1$S, Gs=a1$Gs, n_plants=a1$n_shared_plants, R2w=a1$R2w,
    crit2="加权读法_保守97.5%", S2=a2$S, Gs2=a2$Gs, n_plants2=a2$n_shared_plants, R2w2=a2$R2w,
    crit3="最严读法_maxPC_中位", S3=a3$S, Gs3=a3$Gs, n_plants3=a3$n_shared_plants, R2w3=a3$R2w) }))
cat("\n[Q2 最小可行组合（帕累托：总株数 S×Gs 最小）]\n"); print(minimal, row.names=FALSE)
write.table(minimal, file.path(D,"out/q2_minimal_combination.tsv"), sep="\t", quote=FALSE, row.names=FALSE)

## 最小可行组合及其邻域的可估性（每树 1 观测；零合成的真实 K71 + 共享株）
sel <- rbind(data.frame(S=0,Gs=0), data.frame(S=minimal$S[1], Gs=minimal$Gs[1]),
             data.frame(S=minimal$S2[1], Gs=minimal$Gs2[1]),
             data.frame(S=20,Gs=3), data.frame(S=20,Gs=6), data.frame(S=30,Gs=6))
sel <- unique(sel[!is.na(sel$S),])
pw <- do.call(rbind, lapply(seq_len(nrow(sel)), function(i){
  a <- augment_real_with_shared(R, DC, sel$S[i], sel$Gs[i], 1.0, 0, seed=mkseed(32000+i))
  Kn <- a$K/mean(diag(a$K)); Kn <- Kn + diag(a$n)*1e-6
  FF <- make_fast(Kn, diag(a$n), model.matrix(~factor(a$garden)))
  r2 <- weighted_R2_top5(a$K, a$garden)$R2w
  do.call(rbind, lapply(c(0.3,0.5), function(v){
    rr <- sim_power(FF, a$garden, 1:a$n, v, NREP, seed=mkseed(33000+i*100+v*10), G=DC$G, ncores=NCORES)
    s <- summarize_power(rr); s$S <- sel$S[i]; s$Gs <- sel$Gs[i]; s$n_tree <- a$n; s$reps <- 1; s$R2w <- r2; s }))}))
cat("\n[Q2 可估性（每树 1 观测）]\n")
print(pw[,c("S","Gs","n_tree","R2w","v_true","power_wald","power_wald_lo","power_wald_up","power_lrt","y9_rate","edge_u_rate")], row.names=FALSE)
write.table(pw, file.path(D,"out/q2_power_shared.tsv"), sep="\t", quote=FALSE, row.names=FALSE)
writeLines(toJSON(list(task="D1 Q2", node=as.character(Sys.info()["nodename"]), R=R.version.string,
  seed_base=SEEDBASE, B=B, nrep=NREP, b_mean_between=BMEAN,
  time_cst=format(Sys.time(),tz="Asia/Shanghai","%F %T CST"),
  calib_S0_R2w=res$R2w_med[res$arm=="clone_b0" & res$S==0 & res$Gs==2],
  psd_max_primary=max(res$psd_rel_frob_max[res$arm=="clone_b0"]),
  minimal=lapply(seq_len(nrow(minimal)), function(i) as.list(minimal[i,]))),
  auto_unbox=TRUE, pretty=TRUE, digits=6), file.path(D,"out/q2_summary.json"))
cat("\n[代码统计|可信] Q2 完成\n")
