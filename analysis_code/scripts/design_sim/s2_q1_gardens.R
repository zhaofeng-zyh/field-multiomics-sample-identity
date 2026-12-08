#!/usr/bin/env Rscript
# D1 阶段 2（Q1）：园数 vs 可分性。
# 主证据 = 真实 6 园的**穷举子集**（零合成）+ 真实 K 的池/园内特征值分解（确定性）。
# 合成 G>6 段按冻结 PREREG §4.1 的校准门处置（见 out/q1_calibration.json）。
D <- file.path(Sys.getenv("DATA_DIR", "."), "project/_analysis/31_design_requirement_sim_20260904")
source(file.path(D,"scripts/d1_core.R")); source(file.path(D,"scripts/d1_power.R"))
suppressMessages(library(jsonlite))
args <- commandArgs(trailingOnly=TRUE)
NCORES <- if(length(args)>=1) as.integer(args[1]) else 32
B      <- if(length(args)>=2) as.integer(args[2]) else 500
NREP   <- if(length(args)>=3) as.integer(args[3]) else 500
SEED0  <- 20260904
R <- load_real(); DC <- decompose_real(R)

## ---------- A：真实园穷举子集（零合成，确定性） ----------
row_of <- function(K, g, tag, G, hz) {
  m <- weighted_R2_top5(K, g); a <- R2_all_and_resid(K, g)
  data.frame(G=G, gardens=tag, n_tree=nrow(K), R2w=m$R2w, R2w_adj=m$R2w_adj,
    PC1_R2=m$PC1_R2, R2_all=a$R2_all, rho_resid=a$rho_resid,
    tier=tier_of(m$R2w), tier_adj=tier_of(m$R2w_adj), has_zuxiang=hz)
}
ex <- list(row_of(R$K71, R$g71, "ALL6(基线)", 6, TRUE))
for (G in 2:6) for (cmb in combn(6, G, simplify=FALSE)) {
  sel <- R$g71 %in% DC$ug[cmb]
  ex[[length(ex)+1]] <- row_of(R$K71[sel,sel], R$g71[sel],
      paste(DC$ug[cmb],collapse="+"), G, "祖祥" %in% DC$ug[cmb]) }
ex <- do.call(rbind, ex)
write.table(ex, file.path(D,"out/q1_exact_subsets.tsv"), sep="\t", quote=FALSE, row.names=FALSE)
sub <- ex[ex$gardens!="ALL6(基线)",]
agg <- do.call(rbind, lapply(2:6, function(G){ d<-sub[sub$G==G,]
  data.frame(G=G, n_comb=nrow(d), n_tree_min=min(d$n_tree), n_tree_max=max(d$n_tree),
    R2w_min=min(d$R2w), R2w_med=median(d$R2w), R2w_max=max(d$R2w),
    R2w_adj_med=median(d$R2w_adj), rho_resid_med=median(d$rho_resid),
    n_separable=sum(d$R2w<=THR_SEP_MAIN), n_vif5=sum(d$R2w<THR_VIF5_R2)) }))
cat("[Q1-A 真实园穷举子集（零合成）]\n"); print(agg, row.names=FALSE)
cat("\n[Q1-A 可分（R2w<=0.70）的子集清单]\n")
sep <- sub[sub$R2w<=THR_SEP_MAIN, c("G","gardens","n_tree","R2w","R2w_adj","rho_resid","has_zuxiang")]
if (nrow(sep)) print(sep[order(sep$R2w),], row.names=FALSE) else cat("  （无）\n")
cat(sprintf("\n[Q1-A 斯皮尔曼 相关(G, R2w)] = %.3f （n=%d 个真实子集）\n",
   cor(sub$G, sub$R2w, method="spearman"), nrow(sub)))
cat(sprintf("[Q1-A 含/不含祖祥 的 R2w 中位] 含=%.4f  不含=%.4f\n",
   median(sub$R2w[sub$has_zuxiang]), median(sub$R2w[!sub$has_zuxiang])))

## ---------- B：机制分解（真实 K，确定性）：top-k 特征值来自「园池」还是「园内」 ----------
Zg <- model.matrix(~0+factor(R$g71)); Kpool <- Zg %*% DC$M %*% t(Zg)
Kwin <- matrix(0,71,71)
for (i in seq_along(DC$ug)) { ix <- which(R$g71==DC$ug[i]); Kwin[ix,ix] <- DC$Rblocks[[i]] }
Epool <- sort(eigen(Kpool,symmetric=TRUE,only.values=TRUE)$values, decreasing=TRUE)
Ewin  <- sort(eigen(Kwin, symmetric=TRUE,only.values=TRUE)$values, decreasing=TRUE)
Ereal <- sort(eigen(R$K71,symmetric=TRUE,only.values=TRUE)$values, decreasing=TRUE)
mech <- data.frame(rank=1:10, eig_real=Ereal[1:10], eig_pool=Epool[1:10], eig_within=Ewin[1:10])
cat("\n[Q1-B 机制：真实 K 的 top-10 特征值 vs 园池部分 / 园内部分]\n"); print(round(mech,4), row.names=FALSE)
cat(sprintf("园池部分秩<=G=6；其特征向量整体落在园哑变量列空间 ⇒ R2=1。第5个园池特征值=%.4f，最大园内特征值=%.4f\n",
   Epool[5], Ewin[1]))
write.table(mech, file.path(D,"out/q1_mechanism_eigen.tsv"), sep="\t", quote=FALSE, row.names=FALSE)

## ---------- C：合成生成器 v2 的校准门 + 保真度（LOO） ----------
cal_G6 <- weighted_R2_top5(build_design_K(DC, 1:6)$K, build_design_K(DC,1:6)$garden)$R2w
set.seed(SEED0)
cal <- sapply(1:B, function(b) { bb <- build_design_K(DC, 1:6); weighted_R2_top5(bb$K,bb$garden)$R2w })
q <- quantile(cal, c(.025,.5,.975)); CALIB <- (0.8087>=q[1] && 0.8087<=q[3])
loo <- do.call(rbind, lapply(1:6, function(i){
  keep <- setdiff(1:6, i); sel <- R$g71 %in% DC$ug[keep]
  exact <- weighted_R2_top5(R$K71[sel,sel], R$g71[sel])$R2w
  bb <- build_design_K(DC, keep); synth <- weighted_R2_top5(bb$K, bb$garden)$R2w
  data.frame(dropped=DC$ug[i], exact_R2w=exact, synth_R2w=synth, err=synth-exact) }))
cat("\n[Q1-C 生成器 v2 校准门]\n")
cat(sprintf("  G=6 源园=真实6园: 2.5%%=%.4f 中位=%.4f 97.5%%=%.4f ；真实 0.8087 → %s\n",
   q[1],q[2],q[3], if(CALIB)"PASS" else "FAIL(生成器偏高，按冻结规则 G>6 合成段不作定量结论)"))
print(loo, row.names=FALSE)
cat(sprintf("  LOO 保真度：偏差中位 %+.4f，最大 |偏差| %.4f\n", median(loo$err), max(abs(loo$err))))
write.table(loo, file.path(D,"out/q1_generator_loo.tsv"), sep="\t", quote=FALSE, row.names=FALSE)

## ---------- D：合成园数曲线（**方向性参考，按校准门不作定量结论**） ----------
Gs <- c(3,4,5,6,8,10,12,15,20,25,30,40)
cur <- do.call(rbind, lapply(Gs, function(G){
  r <- do.call(rbind, mclapply(1:B, function(b){
    set.seed(mkseed(G*100000 + b))
    src <- if (G<=6) sample(1:6,G) else sample(1:6,G,replace=TRUE)
    bb <- build_design_K(DC, src); m <- weighted_R2_top5(bb$K, bb$garden)
    a <- R2_all_and_resid(bb$K, bb$garden)
    data.frame(R2w=m$R2w, adj=m$R2w_adj, PC1=m$PC1_R2, rho=a$rho_resid, n=bb$n, psd=bb$psd_rel_frob)
  }, mc.cores=NCORES))
  qq <- quantile(r$R2w,c(.025,.5,.975))
  data.frame(G=G, B=B, n_tree_med=median(r$n), R2w_lo=qq[1], R2w_med=qq[2], R2w_up=qq[3],
    R2w_adj_med=median(r$adj), PC1_med=median(r$PC1), rho_resid_med=median(r$rho),
    psd_rel_frob_max=max(r$psd), p_separable=mean(r$R2w<=THR_SEP_MAIN), tier_med=tier_of(median(r$R2w)))
}))
cat("\n[Q1-D 合成园数曲线（校准门未过 ⇒ 只作方向性参考）]\n")
print(cur[,c("G","n_tree_med","R2w_lo","R2w_med","R2w_up","R2w_adj_med","rho_resid_med","psd_rel_frob_max","p_separable")], row.names=FALSE)
write.table(cur, file.path(D,"out/q1_garden_count_curve.tsv"), sep="\t", quote=FALSE, row.names=FALSE)

## ---------- E：可估性（真实子集，零合成） ----------
pick <- rbind(sub[which.min(sub$R2w),], sub[sub$gardens=="困鹿山+景迈+牛洛河+祖祥+茶博园+邦崴",])
pick <- unique(rbind(sub[which.min(sub$R2w),], ex[1,]))
pw <- do.call(rbind, lapply(seq_len(nrow(pick)), function(i){
  tag <- pick$gardens[i]
  sel <- if (tag=="ALL6(基线)") rep(TRUE,71) else R$g71 %in% strsplit(tag,"\\+")[[1]]
  Ks <- R$K71[sel,sel]; Ks <- Ks/mean(diag(Ks)); Ks <- Ks + diag(sum(sel))*1e-6
  gsel <- as.integer(factor(R$g71[sel])); nt <- sum(sel)
  FF <- make_fast(Ks, diag(nt), model.matrix(~factor(gsel)))
  do.call(rbind, lapply(c(0.3,0.5), function(v){
    r <- sim_power(FF, gsel, 1:nt, v, NREP, seed=mkseed(91000+i*100+v*10), G=max(gsel), ncores=NCORES)
    s <- summarize_power(r); s$subset <- tag; s$G <- max(gsel); s$n_tree <- nt; s$reps <- 1
    s$R2w <- pick$R2w[i]; s })) }))
cat("\n[Q1-E 真实子集的可估性（每树 1 样，零合成）]\n")
print(pw[,c("subset","G","n_tree","R2w","v_true","power_wald","power_wald_lo","power_wald_up","y9_rate","edge_u_rate")], row.names=FALSE)
write.table(pw, file.path(D,"out/q1_power_real_subsets.tsv"), sep="\t", quote=FALSE, row.names=FALSE)

writeLines(toJSON(list(task="D1 Q1", node=as.character(Sys.info()["nodename"]), R=R.version.string,
  seed_base=SEED0, B=B, nrep=NREP, time_cst=format(Sys.time(),tz="Asia/Shanghai","%F %T CST"),
  calibration=list(target=0.8087,q025=unname(q[1]),q50=unname(q[2]),q975=unname(q[3]),PASS=CALIB,
     loo_median_err=median(loo$err), loo_max_abs_err=max(abs(loo$err))),
  exact=list(baseline_R2w=ex$R2w[1], baseline_R2_all=ex$R2_all[1], baseline_rho_resid=ex$rho_resid[1],
     spearman_G_R2w=cor(sub$G,sub$R2w,method="spearman"), n_subsets=nrow(sub),
     n_separable=sum(sub$R2w<=THR_SEP_MAIN),
     best=as.list(sub[which.min(sub$R2w),])),
  mechanism=list(eig_pool_5=Epool[5], eig_within_1=Ewin[1], pool_rank_max=6),
  synth_curve_usable=FALSE),
  auto_unbox=TRUE, pretty=TRUE, digits=6), file.path(D,"out/q1_summary.json"))
cat("\n[代码统计|可信] Q1 完成\n")
