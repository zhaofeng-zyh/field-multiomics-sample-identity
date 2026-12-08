#!/usr/bin/env Rscript
# D1 阶段 4（Q3）：可分设计下的样本量与功效。
# 设计族 = build_layered_K（r=1 时还原真实 K71，R2w 误差 −0.0029）+ Q2 的跨园共享基因型。
# 判据：功效 ≥0.80（主 Wald / 次 LRT）且 Y9 触发率 ≤0.50（主，方法学 v1.1 L132）/ ≤0.20（次，本任务新定）。
D <- file.path(Sys.getenv("DATA_DIR", "."), "project/_analysis/31_design_requirement_sim_20260904")
source(file.path(D,"scripts/d1_core.R")); source(file.path(D,"scripts/d1_power.R"))
suppressMessages(library(jsonlite))
args <- commandArgs(trailingOnly=TRUE)
NCORES <- if(length(args)>=1) as.integer(args[1]) else 32
NREP   <- if(length(args)>=2) as.integer(args[2]) else 400
R <- load_real(); DC <- decompose_real(R)

## 每个 r 下，选取使 R2w<=0.70 的最小共享基因型数（Gs=3 固定，S 从小到大搜索）
GS_FIX <- 6   # Q2 结果：Gs=6（每个共享基因型种进全部 6 园）是帕累托最优
# S 的选取用 **最严读法**（P3 已登记口径：前5个 PC 任一 R2 超档即取最高档）——更保守
find_S <- function(r) {
  for (S in c(0,2,4,6,8,10,12,15,20,25,30,40,50,60,80,100,120)) {
    v <- replicate(20, { a <- build_layered_K(R,DC,r,S,GS_FIX,1.0,0,seed=mkseed(41000+r*1000+S))
      weighted_R2_top5(a$K,a$garden)$max_R2 })
    if (median(v) <= THR_SEP_MAIN) return(S)
  }; NA }
RS <- c(1,2,3,4,6)
Sneed <- sapply(RS, find_S)
cat("[Q3 每档 r 达可分所需共享基因型数（Gs=6，最严读法）]\n")
print(data.frame(r=RS, n_local=71*RS, S_needed=Sneed), row.names=FALSE)

make_design <- function(r, S, reps) {
  a <- build_layered_K(R, DC, r, S, GS_FIX, 1.0, 0, seed=mkseed(42000+r*100+S))
  nt <- a$n; Kn <- a$K/mean(diag(a$K)); Kn <- Kn + diag(nt)*1e-6
  ti <- rep(1:nt, each=reps); n <- nt*reps
  Z <- matrix(0,n,nt); Z[cbind(1:n,ti)] <- 1
  gi <- a$garden[ti]; X <- model.matrix(~factor(gi))
  mm <- weighted_R2_top5(a$K, a$garden)
  list(F=make_fast(Kn,Z,X), gi=gi, ti=ti, nt=nt, n=n, G=DC$G,
       R2w=mm$R2w, maxR2=mm$max_R2, psd=a$psd_rel_frob)
}
cells <- list()
for (i in seq_along(RS)) for (reps in c(1,2,3)) for (armS in c("shared","none")) {
  S <- if (armS=="shared") Sneed[i] else 0
  if (is.na(S)) next
  if (armS=="none" && reps==2) next            # 对照臂只跑 reps=1,3 以省算力
  for (v in (if (armS=="shared") c(0.3,0.5) else c(0.5))) {
    cells[[length(cells)+1]] <- list(r=RS[i], reps=reps, arm=armS, S=S, v=v) } }
cat(sprintf("[Q3] 网格 %d 格 × nrep=%d\n", length(cells), NREP))
res <- do.call(rbind, lapply(seq_along(cells), function(k){
  cc <- cells[[k]]; d <- make_design(cc$r, cc$S, cc$reps)
  t0 <- Sys.time()
  rr <- sim_power(d$F, d$gi, d$ti, cc$v, NREP, seed=mkseed(43000+k), G=d$G, ncores=NCORES)
  s <- summarize_power(rr)
  s$arm <- cc$arm; s$r_layer <- cc$r; s$S <- cc$S; s$Gs <- GS_FIX; s$reps <- cc$reps
  s$n_tree <- d$nt; s$n_obs <- d$n; s$R2w <- d$R2w; s$maxR2 <- d$maxR2; s$psd_rel_frob <- d$psd
  s$separable <- d$R2w <= THR_SEP_MAIN; s$separable_strict <- d$maxR2 <= THR_SEP_MAIN
  s$pass_power <- s$power_wald >= POWER_TARGET
  s$pass_y9_main <- s$y9_rate <= Y9_MAIN; s$pass_y9_second <- s$y9_rate <= Y9_SECOND
  s$pass_all_main <- s$separable_strict && s$pass_power && s$pass_y9_main
  s$secs <- as.numeric(difftime(Sys.time(),t0,units="secs"))
  cat(sprintf("  [%2d/%2d] arm=%-6s r=%d S=%2d reps=%d nt=%4d nobs=%4d R2w=%.3f v=%.1f power=%.3f[%.3f,%.3f] lrt=%.3f y9=%.3f (%.0fs)\n",
    k, length(cells), cc$arm, cc$r, cc$S, cc$reps, d$nt, d$n, d$R2w, cc$v,
    s$power_wald, s$power_wald_lo, s$power_wald_up, s$power_lrt, s$y9_rate, s$secs))
  s }))
write.table(res, file.path(D,"out/q3_sample_size_power.tsv"), sep="\t", quote=FALSE, row.names=FALSE)
cat("\n[Q3 主判：可分 且 功效>=0.80 且 Y9<=0.50 的格子]\n")
ok <- res[res$pass_all_main,]
if (nrow(ok)) print(ok[order(ok$n_obs), c("arm","r_layer","S","reps","n_tree","n_obs","R2w","maxR2","v_true","power_wald","power_wald_lo","power_lrt","y9_rate","pass_y9_second")], row.names=FALSE) else cat("  （本网格内无格子同时满足）\n")
writeLines(toJSON(list(task="D1 Q3", node=as.character(Sys.info()["nodename"]), R=R.version.string,
  seed_base=SEEDBASE, nrep=NREP, Gs_fixed=GS_FIX,
  time_cst=format(Sys.time(),tz="Asia/Shanghai","%F %T CST"),
  S_needed=as.list(setNames(Sneed, paste0("r",RS))),
  n_cells=nrow(res), n_pass_main=sum(res$pass_all_main),
  minimal_pass=if(sum(res$pass_all_main)) as.list(res[res$pass_all_main,][order(res$n_obs[res$pass_all_main]),][1,]) else NULL),
  auto_unbox=TRUE, pretty=TRUE, digits=6), file.path(D,"out/q3_summary.json"))
cat("\n[代码统计|可信] Q3 完成\n")
