# E2·P3 检验：衰减是否与基因无关（按基线 |logFC| 十分位分箱，箱内回归斜率应一致）
# 预注册 PREREG_E2 sha256 cea6b039… ；本脚本复用 a1_attenuation.R 的同一注入算子。
suppressMessages({library(edgeR); library(limma)})
set.seed(20260904)
OUT  <- file.path(Sys.getenv("DATA_DIR", "."), "analysis/A1")
DEST <- file.path(Sys.getenv("DATA_DIR", "."), "project/_analysis/40_E2_test_20260904")
REPS <- as.integer(Sys.getenv("P3_REPS","100"))
src <- readLines(file.path(OUT, "a1_factorial_fields.R"))
end <- grep("^## ---------- 压力测试", src)[1] - 1
stopifnot(!is.na(end), end > 100)
eval(parse(text = paste(src[1:end], collapse = "\n")))
base_lfc <- base$logFC
stopifnot(length(base_lfc) == 24383)

BIN <- cut(abs(base_lfc), breaks = quantile(abs(base_lfc), probs = seq(0,1,.1)),
           include.lowest = TRUE, labels = FALSE)
DOSES <- c(1,2,3)
res <- list()
for (k in DOSES) {
  sl <- matrix(NA_real_, nrow = REPS, ncol = 10)
  for (i in seq_len(REPS)) {
    md <- check_inv(inject_pair(meta0, k, cross = TRUE), "A")
    z  <- exact_garden_test(garden_matrix(md))$logFC
    for (b in 1:10) {
      ok <- BIN == b
      sl[i, b] <- unname(coef(lm(z[ok] ~ base_lfc[ok]))[2])
    }
  }
  for (b in 1:10) res[[length(res)+1]] <- data.frame(
    k = k, bin = b, n_gene = sum(BIN == b),
    margin_med = median(abs(base_lfc)[BIN == b]),
    slope_med = median(sl[, b]),
    slope_lo = unname(quantile(sl[, b], .05)),
    slope_hi = unname(quantile(sl[, b], .95)))
}
tb <- do.call(rbind, res)
tb$pred <- 1 - 2 * tb$k / 45
cat("=== 分箱斜率（预测 1−2k/45 与基因无关）===\n"); print(tb, row.names = FALSE)
cat("\n=== P3 判据：箱间斜率是否随效应量系统变化 ===\n")
for (k in DOSES) {
  s <- tb[tb$k == k, ]
  ct <- suppressWarnings(cor.test(s$margin_med, s$slope_med, method = "spearman"))
  cat(sprintf("  k=%d: 箱间斜率范围 [%.4f, %.4f]，与效应量 Spearman rho=%.3f, p=%.4f → %s\n",
      k, min(s$slope_med), max(s$slope_med), ct$estimate, ct$p.value,
      ifelse(ct$p.value > 0.05, "无系统趋势(支持基因无关)", "有系统趋势(证伪基因无关)")))
}
write.csv(tb, file.path(DEST, sprintf("e2_p3_result_reps%d.csv", REPS)), row.names = FALSE)
cat(sprintf("\n[代码统计|可信] REPS=%d，产物写入 %s\n", REPS, DEST))
