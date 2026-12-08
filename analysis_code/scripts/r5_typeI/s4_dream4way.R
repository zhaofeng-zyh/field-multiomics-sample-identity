#!/usr/bin/env Rscript
# ── R5 校准 · 步骤4：四法【同口径】对照（补入 dream）────────────────────
#
# 为什么另起一个脚本而不是改 s3：dream 逐基因拟合混合模型，比 limma 慢 2~3 个数量级。
#   若把 s3 的 1000×3000 规模套给 dream，单是它一项就要十几小时。
#   ⇒ 本脚本在【同一批随机种子】下缩小规模，让四法跑在【完全相同的模拟数据】上，
#     保证是同口径比较；s3 的大规模三法结果作为稳健性佐证（两者应一致）。
# lme4 取自统一的共享库（环境变量 R_LIBS_EXTRA）：各机本地版本实测不一致（2.0.6 / 2.0.1）。
SHARED <- Sys.getenv("R_LIBS_EXTRA", "")
.libPaths(c(SHARED, .libPaths()))
suppressMessages({library(variancePartition); library(limma); library(edgeR)
                  library(vegan); library(statmod); library(BiocParallel); library(parallel)})
stopifnot(dirname(attr(packageDescription("lme4"), "file")) |> startsWith(SHARED) ||
          grepl(SHARED, find.package("lme4"), fixed = TRUE))   # 断言 lme4 真来自共享库
C <- file.path(Sys.getenv("DATA_DIR", "."), "project/_analysis/58_R5_typeI_calibration_20260916")
a <- commandArgs(TRUE)
NSIM  <- as.integer(if (length(a) >= 1) a[1] else 200)
NGENE <- as.integer(if (length(a) >= 2) a[2] else 1000)
NCORE <- as.integer(if (length(a) >= 3) a[3] else 8)
TAG   <- if (length(a) >= 4) a[4] else "4way"
set.seed(20260916)

d <- readRDS(file.path(C,"out/step2_mat90.rds")); M <- d$M; meta <- d$meta
gard <- factor(meta$garden_en); grp <- factor(meta$grp, levels = c("PT","AT"))
y <- DGEList(M); keep <- filterByExpr(y, group = gard)
y <- calcNormFactors(y[keep, , keep.lib.sizes = FALSE])
V <- voom(y, model.matrix(~ gard))$E
Xg <- model.matrix(~ 0 + gard); fitg <- lmFit(V, Xg); gm <- fitg$coefficients
n_g <- as.numeric(table(gard)); MSW <- fitg$sigma^2
MSB <- apply(gm, 1, function(m) sum(n_g*(m - weighted.mean(m,n_g))^2)/(length(n_g)-1))
n_bar <- (sum(n_g) - sum(n_g^2)/sum(n_g))/(length(n_g)-1)
pool <- data.frame(mu = rowMeans(V), sB = sqrt(pmax((MSB-MSW)/n_bar, 0)), sW = sqrt(MSW))
cat(sprintf("[代码统计|可信] 方差池基因 %d；variancePartition %s；lme4 %s\n",
            nrow(pool), packageVersion("variancePartition"), packageVersion("lme4")))

Xn <- model.matrix(~ grp); gard_chr <- as.character(gard)
md <- data.frame(grp = grp, garden = gard); rownames(md) <- colnames(V)
gt <- factor(tapply(as.character(grp), gard, function(z) z[1])[levels(gard)], levels = c("PT","AT"))

one <- function(s) {
  set.seed(20260916 + s)                       # 🔴 与 s3 同种子 ⇒ 同一批模拟数据
  ix <- sample(nrow(pool), NGENE, replace = TRUE); p <- pool[ix, ]
  b <- matrix(rnorm(NGENE*6,0,1), NGENE, 6) * p$sB; colnames(b) <- levels(gard)
  Y <- p$mu + b[, gard_chr] + matrix(rnorm(NGENE*90,0,1), NGENE, 90) * p$sW  # 树型效应 = 0
  rownames(Y) <- paste0("g", seq_len(NGENE)); colnames(Y) <- colnames(V)
  r <- list()
  r$limma_naive <- topTable(eBayes(lmFit(Y, Xn)), coef=2, number=Inf, sort.by="none")$P.Value
  dc <- duplicateCorrelation(Y, Xn, block = gard)
  r$limma_dupcor <- topTable(eBayes(lmFit(Y, Xn, block=gard, correlation=dc$consensus.correlation)),
                             coef=2, number=Inf, sort.by="none")$P.Value
  Gm <- t(apply(Y, 1, function(v) tapply(v, gard, mean)))
  r$garden_centroid <- topTable(eBayes(lmFit(Gm, model.matrix(~ gt))), coef=2, number=Inf, sort.by="none")$P.Value
  # dream：树型固定 + 园随机 （混合模型）
  fd <- suppressMessages(dream(Y, ~ grp + (1|garden), md, BPPARAM = SerialParam()))
  r$dream <- topTable(suppressMessages(eBayes(fd)), coef="grpAT", number=Inf, sort.by="none")$P.Value
  r$permanova_sample <- adonis2(dist(t(Y)) ~ grp, permutations=999)$`Pr(>F)`[1]
  r$permanova_garden <- adonis2(dist(t(Gm)) ~ gt, permutations=999)$`Pr(>F)`[1]
  r
}
cat(sprintf("  同口径模拟 %d 次 × %d 基因，%d 核\n", NSIM, NGENE, NCORE))
res <- mclapply(seq_len(NSIM), one, mc.cores = NCORE)
stopifnot(!any(vapply(res, inherits, TRUE, "try-error")))

mk <- function(m, per_gene) {
  if (per_gene) { P <- unlist(lapply(res, `[[`, m))
    fp <- vapply(res, function(r) sum(p.adjust(r[[m]],"BH") < 0.05), 0)
  } else { P <- vapply(res, function(r) r[[m]], 0); fp <- NA_real_ }
  data.frame(method=m, n_test=length(P), typeI_005=mean(P<0.05), typeI_001=mean(P<0.01),
             mean_FP_per_run=if (per_gene) mean(fp) else NA_real_,
             ks_unif_p=suppressWarnings(ks.test(P,"punif")$p.value))
}
out <- rbind(do.call(rbind, lapply(c("limma_naive","limma_dupcor","garden_centroid","dream"), mk, per_gene=TRUE)),
             do.call(rbind, lapply(c("permanova_sample","permanova_garden"), mk, per_gene=FALSE)))
out$typeI_005_CI <- sprintf("[%.4f,%.4f]",
  out$typeI_005 - 1.96*sqrt(out$typeI_005*(1-out$typeI_005)/out$n_test),
  out$typeI_005 + 1.96*sqrt(out$typeI_005*(1-out$typeI_005)/out$n_test))
cat("\n[代码统计|可信] 四法同口径 type-I（名义 0.05）\n"); print(out, row.names=FALSE, digits=4)
saveRDS(list(out=out, res=res, nsim=NSIM, ngene=NGENE), file.path(C, sprintf("out/step4_%s.rds", TAG)))
write.csv(out, file.path(C, sprintf("out/step4_typeI_%s.csv", TAG)), row.names=FALSE)
