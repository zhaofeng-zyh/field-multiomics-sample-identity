#!/usr/bin/env Rscript
# 独立复核稿件里的数字：① 方差分解四数从 step2 原始产物重算（不抄 s3 日志）
#                        ② 三法 step3 vs step4 的逐项差由代码算（不心算、不给界）
suppressMessages({library(limma); library(edgeR)})
C <- file.path(Sys.getenv("DATA_DIR", "."), "project/_analysis/58_R5_typeI_calibration_20260916")
d <- readRDS(file.path(C,"out/step2_mat90.rds")); M <- d$M; meta <- d$meta
gard <- factor(meta$garden_en)
cat(sprintf("[代码统计|可信] step2 原始矩阵 %d 基因 x %d 样\n", nrow(M), ncol(M)))
y <- DGEList(M); keep <- filterByExpr(y, group = gard)
y <- calcNormFactors(y[keep, , keep.lib.sizes = FALSE])
V <- voom(y, model.matrix(~ gard))$E
fitg <- lmFit(V, model.matrix(~ 0 + gard)); gm <- fitg$coefficients
n_g <- as.numeric(table(gard)); MSW <- fitg$sigma^2
MSB <- apply(gm, 1, function(m) sum(n_g*(m - weighted.mean(m,n_g))^2)/(length(n_g)-1))
n_bar <- (sum(n_g) - sum(n_g^2)/sum(n_g))/(length(n_g)-1)
vB <- pmax((MSB - MSW)/n_bar, 0)
cat(sprintf("  ① filterByExpr 保留 %d / %d 基因\n", nrow(V), nrow(M)))
cat(sprintf("  ② 园间方差分量 >0 的基因 %d = %.2f%%\n", sum(vB>0), 100*mean(vB>0)))
cat(sprintf("  ③ 中位 sqrt(园间) = %.4f\n", median(sqrt(vB))))
cat(sprintf("  ④ 中位 sqrt(园内) = %.4f\n", median(sqrt(MSW))))
cat("  —— 稿件写的是 30491 / 56018 / 98.3% / 0.446 / 0.745 ——\n")
ok <- c(nrow(V)==30491, nrow(M)==56018, abs(100*mean(vB>0)-98.3)<0.05,
        abs(median(sqrt(vB))-0.446)<5e-4, abs(median(sqrt(MSW))-0.745)<5e-4)
cat(sprintf("  逐项吻合: %s\n", paste(ifelse(ok,"✓","🔴"), collapse=" ")))
if (!all(ok)) { cat("🔴 FAIL 稿件数字与原始产物不符\n"); quit(status=1) }

a <- read.csv(file.path(C,"out/step3_typeI_full.csv"), stringsAsFactors=FALSE)
b <- read.csv(file.path(C,"out/step4_typeI_4way.csv"), stringsAsFactors=FALSE)
m <- merge(a[,c("method","typeI_005")], b[,c("method","typeI_005")], by="method", suffixes=c("_s3","_s4"))
m$diff <- abs(m$typeI_005_s3 - m$typeI_005_s4)
m <- m[order(-m$diff), ]
cat("\n[代码统计|可信] step3(3,000,000 tests) vs step4(200,000 tests) 逐项差\n")
print(m, row.names=FALSE, digits=6)
cat(sprintf("\n  最大差 = %.6f，出自 %s\n", max(m$diff), m$method[1]))
cat(sprintf("  稿件应写：the largest discrepancy was %.4f (%s)\n", max(m$diff),
            c(limma_naive="limma ignoring garden", limma_dupcor="limma + duplicateCorrelation",
              garden_centroid="garden-centroid")[m$method[1]]))
