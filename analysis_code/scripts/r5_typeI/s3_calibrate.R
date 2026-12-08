#!/usr/bin/env Rscript
# ── R5 type-I / FDR 校准 ────────────────────────────────────────────────
#
# R5 原文缺口：no null-effect ground truth, no rejection rule, no false-positive
#   count；limma / dream / duplicateCorrelation / PERMANOVA 的经验 type-I 未比较。
#
# 设计取舍（为什么是参数模拟而不是园内置换）：
#   园内置换会保留 86.97% 的园结构 → 零假设下仍带走真实的园间差异，
#   属【保守偏倚】，会低估朴素方法的 type-I 膨胀，等于替被检验的方法开脱。
#   参数模拟可以精确地令「树型效应 = 0」而【保留园级随机方差】，
#   这才是 R5 要的 null-effect ground truth。
#
# 方差结构从真实数据估计（不是编数）：每基因按园做单因素分解，
#   得 between-garden 与 within-garden 两个分量，成对抽样后原样注入模拟。
suppressMessages({library(limma); library(edgeR); library(vegan)
                  library(statmod); library(parallel)})
C <- file.path(Sys.getenv("DATA_DIR", "."), "project/_analysis/58_R5_typeI_calibration_20260916")
a <- commandArgs(TRUE)
NSIM  <- as.integer(if (length(a) >= 1) a[1] else 500)
NGENE <- as.integer(if (length(a) >= 2) a[2] else 2000)
NCORE <- as.integer(if (length(a) >= 3) a[3] else 8)
TAG   <- if (length(a) >= 4) a[4] else "full"
set.seed(20260916)

d <- readRDS(file.path(C, "out/step2_mat90.rds")); M <- d$M; meta <- d$meta
gard <- factor(meta$garden_en); grp <- factor(meta$grp, levels = c("PT","AT"))
stopifnot(ncol(M) == 90, nlevels(gard) == 6)
# 园与树型完全嵌套的断言：每个园只有一个树型
stopifnot(all(tapply(as.character(grp), gard, function(z) length(unique(z))) == 1))

# ── 1. 从真实数据估计方差结构 ───────────────────────────────────────────
y <- DGEList(M); keep <- filterByExpr(y, group = gard)
y <- calcNormFactors(y[keep, , keep.lib.sizes = FALSE])
V <- voom(y, model.matrix(~ gard))$E          # 以园为设计，不放树型（H0 不需要）
cat(sprintf("[代码统计|可信] filterByExpr 保留基因 %d / %d\n", nrow(V), nrow(M)))

Xg <- model.matrix(~ 0 + gard)
fitg <- lmFit(V, Xg)
gm   <- fitg$coefficients                              # 每基因 6 个园均值
n_g  <- as.numeric(table(gard))
dfw  <- ncol(V) - ncol(Xg)                             # 90 - 6 = 84
MSW  <- fitg$sigma^2                                   # within-garden MS
MSB  <- apply(gm, 1, function(m) sum(n_g*(m - weighted.mean(m,n_g))^2)/(length(n_g)-1))
n_bar <- (sum(n_g) - sum(n_g^2)/sum(n_g)) / (length(n_g) - 1)
vB <- pmax((MSB - MSW)/n_bar, 0)                       # 园间方差分量，截断于 0
cat(sprintf("[代码统计|可信] 园间方差分量 >0 的基因 %d (%.1f%%)；中位 sqrt(vB)=%.3f 中位 sqrt(MSW)=%.3f\n",
            sum(vB > 0), 100*mean(vB > 0), median(sqrt(vB)), median(sqrt(MSW))))

pool <- data.frame(mu = rowMeans(V), sB = sqrt(vB), sW = sqrt(MSW))

# ── 2. 一次模拟 = 生成 H0 数据 + 五种方法各出一个判决 ───────────────────
Xn <- model.matrix(~ grp)                              # 朴素设计（只有树型）
gard_chr <- as.character(gard)
one_sim <- function(s) {
  set.seed(20260916 + s)
  ix <- sample(nrow(pool), NGENE, replace = TRUE)      # 成对抽样，保留 mu/sB/sW 联合分布
  p  <- pool[ix, ]
  b  <- matrix(rnorm(NGENE*6, 0, 1), NGENE, 6) * p$sB  # 园级随机效应（H0 下仍存在）
  colnames(b) <- levels(gard)
  Y  <- p$mu + b[, gard_chr] + matrix(rnorm(NGENE*90, 0, 1), NGENE, 90) * p$sW
  # 🔴 树型效应恒为 0 —— 这就是 ground truth
  rownames(Y) <- paste0("g", seq_len(NGENE)); colnames(Y) <- colnames(V)
  r <- list()
  # (a) limma 朴素：忽略园结构
  fa <- eBayes(lmFit(Y, Xn)); pa <- topTable(fa, coef = 2, number = Inf, sort.by = "none")$P.Value
  r$limma_naive <- pa
  # (b) limma + duplicateCorrelation(block = garden)
  dc <- duplicateCorrelation(Y, Xn, block = gard)
  fb <- eBayes(lmFit(Y, Xn, block = gard, correlation = dc$consensus.correlation))
  r$limma_dupcor <- topTable(fb, coef = 2, number = Inf, sort.by = "none")$P.Value
  # (c) 园级质心：先按园取均值 → 6 个独立单位 → 3v3
  Gm <- t(apply(Y, 1, function(v) tapply(v, gard, mean)))
  gt <- factor(tapply(as.character(grp), gard, function(z) z[1])[colnames(Gm)], levels = c("PT","AT"))
  fc <- eBayes(lmFit(Gm, model.matrix(~ gt)))
  r$garden_centroid <- topTable(fc, coef = 2, number = Inf, sort.by = "none")$P.Value
  # (d) PERMANOVA 样本级（伪重复）
  D  <- dist(t(Y))
  r$permanova_sample <- adonis2(D ~ grp, permutations = 999)$`Pr(>F)`[1]
  # (e) PERMANOVA 园级质心（C(6,3)=20，最小可能 p = 0.1）
  Dg <- dist(t(Gm))
  r$permanova_garden <- adonis2(Dg ~ gt, permutations = 999)$`Pr(>F)`[1]
  r
}

cat(sprintf("  模拟 %d 次 × %d 基因，%d 核\n", NSIM, NGENE, NCORE))
res <- mclapply(seq_len(NSIM), one_sim, mc.cores = NCORE)
bad <- vapply(res, inherits, TRUE, "try-error"); stopifnot(!any(bad))

# ── 3. 汇总：基因级三法 + PERMANOVA 两法 ────────────────────────────────
gene_m <- c("limma_naive","limma_dupcor","garden_centroid")
tab <- do.call(rbind, lapply(gene_m, function(m) {
  P <- unlist(lapply(res, `[[`, m))
  fdr_any <- vapply(res, function(r) sum(p.adjust(r[[m]], "BH") < 0.05), 0)  # 每次模拟的假阳数
  data.frame(method = m, n_test = length(P),
             typeI_005 = mean(P < 0.05), typeI_001 = mean(P < 0.01),
             # 🔴 H0 下全部为真阴 ⇒ 任何 BH<0.05 的命中都是假阳
             mean_FP_per_run = mean(fdr_any),
             runs_with_any_FP = mean(fdr_any > 0),
             ks_unif_p = suppressWarnings(ks.test(P, "punif")$p.value))
}))
pm <- do.call(rbind, lapply(c("permanova_sample","permanova_garden"), function(m) {
  P <- vapply(res, function(r) r[[m]], 0)
  data.frame(method = m, n_test = length(P), typeI_005 = mean(P < 0.05),
             typeI_001 = mean(P < 0.01), mean_FP_per_run = NA_real_,
             runs_with_any_FP = NA_real_, ks_unif_p = suppressWarnings(ks.test(P,"punif")$p.value))
}))
out <- rbind(tab, pm)
out$typeI_005_CI <- sprintf("[%.4f,%.4f]",
  out$typeI_005 - 1.96*sqrt(out$typeI_005*(1-out$typeI_005)/out$n_test),
  out$typeI_005 + 1.96*sqrt(out$typeI_005*(1-out$typeI_005)/out$n_test))
cat("\n[代码统计|可信] 经验 type-I error（名义 0.05）与 BH<0.05 假阳计数\n")
print(out, row.names = FALSE, digits = 4)
saveRDS(list(out = out, res = res, nsim = NSIM, ngene = NGENE),
        file.path(C, sprintf("out/step3_calib_%s.rds", TAG)))
write.csv(out, file.path(C, sprintf("out/step3_typeI_%s.csv", TAG)), row.names = FALSE)
cat("\nsessionInfo:\n"); print(sessionInfo()$otherPkgs |> names())
