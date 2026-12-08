#!/usr/bin/Rscript
# 冻结模型（M2 变更 B，方法学 v1.1 §C）：y_ij = μ + 园 + 建库批次 + g_i + t_i + e_ij
#   g~N(0,K σ²_g)（K=RNA-GRM 共识臂 70 树子集，diag 均值重标准化=1，+1e-6 岭）
#   主分析 = 90 根际观测；敏感性 = ①树均值(n=70) ②tree-balanced(B/K 每树抽 1，n=70)
# 措辞上限：宿主亲缘相关方差（禁"遗传力/因果"）。
# 记账三元组：seed=20260902（每特征自举 seed=20260902+i；tree-balanced 抽样 seed=20260902）
#            节点=hostname 记入 summary；sommer 版本断言 ==4.4.6（§12c/12c-2）
suppressMessages({library(sommer); library(parallel)})
stopifnot(R.version.string == "R version 4.6.1 (2026-06-24)")
stopifnot(as.character(packageVersion("sommer")) == "4.4.6")

args <- commandArgs(trailingOnly=TRUE)   # <ncores> <nboot> <out_suffix> [maxfeat]
ncores <- as.integer(args[1]); nboot <- as.integer(args[2]); sfx <- args[3]
maxfeat <- if (length(args) >= 4) as.integer(args[4]) else NA_integer_
stopifnot(!is.na(ncores), !is.na(nboot), nzchar(sfx)); if (sfx=="MAIN") sfx <- ""
BASE_SEED <- 20260902L

P <- file.path(Sys.getenv("DATA_DIR", "."), "project/_analysis/23_P3_3.1_3.2_20260902")
K71 <- as.matrix(read.delim(file.path(Sys.getenv("DATA_DIR", "."), "project/_analysis/15_M1M2_run_20260828/out/K_consensus_71.tsv"), row.names=1, check.names=FALSE))
des <- read.delim(file.path(P,"out/design90_with_batch.tsv"))
fe  <- read.delim(file.path(P,"out/features_90.tsv"), check.names=FALSE)
meta<- read.delim(file.path(P,"out/features_meta.tsv"))
stopifnot(nrow(des)==90, all(fe$sample==des$sample), nrow(K71)==71)
trees <- sort(unique(des$tree)); stopifnot(length(trees)==70, all(trees %in% rownames(K71)))
K <- K71[trees,trees]; K <- K/mean(diag(K)); K <- K + diag(70)*1e-6
E <- eigen(K, symmetric=TRUE); L <- E$vectors %*% diag(sqrt(pmax(E$values,0)))

des$garden <- factor(des$garden); des$batch <- factor(des$batch)
des$id <- factor(des$tree, levels=trees); des$tree2 <- des$id
ti <- as.integer(des$id)
X <- model.matrix(~garden+batch, des)

feat_names <- meta$feature
if (!is.na(maxfeat)) feat_names <- feat_names[seq_len(maxfeat)]
fam <- setNames(meta$family, meta$feature)

getvc <- function(fit){
  vc <- summary(fit)$varcomp; rn <- rownames(vc)
  iu <- grep("^u:id", rn); it <- grep("^u:tree2", rn); ie <- grep("^units", rn)
  if (length(iu)!=1 || length(it)!=1 || length(ie)!=1) return(NULL)
  c(Vu=vc[iu,"VarComp"], Vt=vc[it,"VarComp"], Ve=vc[ie,"VarComp"], SE=vc[iu,"VarCompSE"])
}
loglik <- function(fit) fit$monitor[1, ncol(fit$monitor)]

run_feature <- function(i){
  fn <- feat_names[i]
  y <- scale(fe[[fn]])[,1]
  dat <- data.frame(y=y, garden=des$garden, batch=des$batch, id=des$id, tree2=des$tree2)
  full <- tryCatch(suppressWarnings(mmer(y~garden+batch, random=~vsr(id,Gu=K)+vsr(tree2),
                   rcov=~units, data=dat, verbose=FALSE, dateWarning=FALSE)), error=function(e) NULL)
  null <- tryCatch(suppressWarnings(mmer(y~garden+batch, random=~vsr(tree2),
                   rcov=~units, data=dat, verbose=FALSE, dateWarning=FALSE)), error=function(e) NULL)
  out <- data.frame(feature=fn, family=fam[[fn]], n_obs=90L, n_tree=70L,
                    ok=FALSE, Vu=NA, Vt=NA, Ve=NA, SE_Vu=NA, prop_g=NA,
                    logLik_full=NA, logLik_null=NA, LRT_D=NA, p_LRT=NA,
                    boot_n_ok=NA, ci_lo=NA, ci_hi=NA, ci_width=NA,
                    uninformative=NA, edge_u=NA, edge_t=NA)
  if (is.null(full)) return(out)
  v <- getvc(full); if (is.null(v)) return(out)
  tot <- v["Vu"]+v["Vt"]+v["Ve"]
  out$ok <- TRUE; out$Vu <- v["Vu"]; out$Vt <- v["Vt"]; out$Ve <- v["Ve"]; out$SE_Vu <- v["SE"]
  out$prop_g <- v["Vu"]/tot
  out$edge_u <- v["Vu"] < 1e-4*tot; out$edge_t <- v["Vt"] < 1e-4*tot   # 2.5 成文口径
  out$logLik_full <- loglik(full)
  if (!is.null(null)) {
    out$logLik_null <- loglik(null)
    D <- 2*(out$logLik_full - out$logLik_null); out$LRT_D <- D
    out$p_LRT <- if (D <= 0) 1 else 0.5*pchisq(D, 1, lower.tail=FALSE)  # 0.5χ²0+0.5χ²1 边界混合
  }
  # 参数化自举（500 次）：从拟合参数模拟 y*，重拟合，收 prop_g* 百分位 CI
  beta <- full$Beta$Estimate; Xb <- as.vector(X %*% beta)
  set.seed(BASE_SEED + i)
  props <- rep(NA_real_, nboot)
  for (b in seq_len(nboot)) {
    g <- sqrt(max(v["Vu"],0)) * as.vector(L %*% rnorm(70))
    tt <- rnorm(70, 0, sqrt(max(v["Vt"],0)))
    e <- rnorm(90, 0, sqrt(max(v["Ve"],0)))
    dat$y <- Xb + g[ti] + tt[ti] + e
    fb <- tryCatch(suppressWarnings(mmer(y~garden+batch, random=~vsr(id,Gu=K)+vsr(tree2),
                    rcov=~units, data=dat, verbose=FALSE, dateWarning=FALSE)), error=function(e) NULL)
    if (is.null(fb)) next
    vb <- getvc(fb); if (is.null(vb)) next
    props[b] <- vb["Vu"]/(vb["Vu"]+vb["Vt"]+vb["Ve"])
  }
  okb <- props[!is.na(props)]
  out$boot_n_ok <- length(okb)
  if (length(okb) >= 100) {
    q <- quantile(okb, c(.025,.975), names=FALSE)
    out$ci_lo <- q[1]; out$ci_hi <- q[2]; out$ci_width <- q[2]-q[1]
    out$uninformative <- (q[2]-q[1]) > 0.6      # 预注册：CI 宽度>0.6 记"无信息"
  }
  out
}

res <- do.call(rbind, mclapply(seq_along(feat_names), run_feature, mc.cores=ncores, mc.preschedule=FALSE))
# 分层 FDR：BH 按特征族（预注册）
res$q_BH_family <- NA_real_
for (f in unique(res$family)) {
  m <- res$family==f & !is.na(res$p_LRT)
  res$q_BH_family[m] <- p.adjust(res$p_LRT[m], "BH")
}
write.table(res, file.path(P, paste0("out/varcomp_main_90obs", sfx, ".tsv")), sep="\t", quote=FALSE, row.names=FALSE)

# ---- 敏感性 ①树均值(n=70)：批次=树内多数（K 园 5 树 2:1 混批，如实近似并记录） ----
agg <- function(v) tapply(v, des$tree, mean)
majb <- sapply(split(as.character(des$batch), des$tree), function(z) names(sort(table(z),decreasing=TRUE))[1])
tg   <- sapply(split(as.character(des$garden), des$tree), `[`, 1)
sens_one <- function(fn, dat70, form_r){
  fit <- tryCatch(suppressWarnings(mmer(y~garden+batch, random=form_r, rcov=~units,
                    data=dat70, verbose=FALSE, dateWarning=FALSE)), error=function(e) NULL)
  if (is.null(fit)) return(c(NA,NA,NA))
  vc <- summary(fit)$varcomp; rn <- rownames(vc)
  iu <- grep("^u:id", rn); ie <- grep("^units", rn)
  if (length(iu)!=1 || length(ie)!=1) return(c(NA,NA,NA))
  c(vc[iu,"VarComp"], vc[ie,"VarComp"], vc[iu,"VarComp"]/(vc[iu,"VarComp"]+vc[ie,"VarComp"]))
}
tm_rows <- lapply(feat_names, function(fn){
  ym <- scale(agg(fe[[fn]]))[,1]
  d70 <- data.frame(y=ym, garden=factor(tg[trees]), batch=factor(majb[trees]), id=factor(trees, levels=trees))
  v <- sens_one(fn, d70, ~vsr(id,Gu=K))
  data.frame(feature=fn, family=fam[[fn]], n_tree=70L, Vu=v[1], Ve=v[2], prop_g=v[3])
})
tm <- do.call(rbind, tm_rows)
write.table(tm, file.path(P, paste0("out/varcomp_sens_treemean", sfx, ".tsv")), sep="\t", quote=FALSE, row.names=FALSE)

# ---- 敏感性 ②tree-balanced：B/K 每树随机抽 1（seed=20260902），n=70 观测 ----
set.seed(BASE_SEED)
pick <- unlist(lapply(split(seq_len(90), des$tree), function(ix) if (length(ix)>1) sample(ix,1) else ix))
pick <- pick[trees]  # 按树序
stopifnot(length(pick)==70, !any(duplicated(pick)))
tb_rows <- lapply(feat_names, function(fn){
  yb <- scale(fe[[fn]][pick])[,1]
  d70 <- data.frame(y=yb, garden=des$garden[pick], batch=des$batch[pick], id=des$id[pick])
  v <- sens_one(fn, d70, ~vsr(id,Gu=K))
  data.frame(feature=fn, family=fam[[fn]], n_obs=70L, Vu=v[1], Ve=v[2], prop_g=v[3])
})
tb <- do.call(rbind, tb_rows)
write.table(tb, file.path(P, paste0("out/varcomp_sens_treebalanced", sfx, ".tsv")), sep="\t", quote=FALSE, row.names=FALSE)

# ---- 汇总 ----
ok <- res[res$ok,]
sm <- list(
  node = as.character(Sys.info()["nodename"]), R = R.version.string,
  sommer = as.character(packageVersion("sommer")),
  seed_scheme = sprintf("main bootstrap: set.seed(%d+i), i=特征序号; tree-balanced 抽样: set.seed(%d)", BASE_SEED, BASE_SEED),
  time_cst = format(Sys.time(), tz="Asia/Shanghai", "%F %T CST"),
  n_features = nrow(res), n_fit_ok = nrow(ok), nboot = nboot,
  n_edge_u = sum(ok$edge_u), n_edge_t = sum(ok$edge_t),
  n_uninformative = sum(ok$uninformative, na.rm=TRUE),
  n_ci_available = sum(!is.na(ok$ci_width)),
  q05_by_family = as.list(tapply(res$q_BH_family<0.05, res$family, sum, na.rm=TRUE)),
  median_prop_g_by_family = as.list(tapply(ok$prop_g, ok$family, median)),
  sens_treemean_spearman = suppressWarnings(cor(ok$prop_g, tm$prop_g[match(ok$feature,tm$feature)], method="spearman", use="complete.obs")),
  sens_treebalanced_spearman = suppressWarnings(cor(ok$prop_g, tb$prop_g[match(ok$feature,tb$feature)], method="spearman", use="complete.obs")),
  effective_n = list(obs=90L, trees=70L, trees_with_3reps=10L, gardens=6L, batch_levels=nlevels(des$batch))
)
writeLines(jsonlite::toJSON(sm, auto_unbox=TRUE, pretty=TRUE, digits=6), file.path(P, paste0("out/varcomp_summary", sfx, ".json")))
cat(sprintf("[代码统计|可信] 3.2 完成：特征 %d 拟合成功 %d；贴边(g) %d 贴边(t) %d 无信息 %d；q<0.05 计数按族=%s\n",
    nrow(res), nrow(ok), sum(ok$edge_u), sum(ok$edge_t), sum(ok$uninformative,na.rm=TRUE),
    paste(names(sm$q05_by_family), unlist(sm$q05_by_family), sep=":", collapse=" ")))
