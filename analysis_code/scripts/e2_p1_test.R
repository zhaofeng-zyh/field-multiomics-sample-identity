# E2·P1 检验：衰减是否服从 slope = 1 − 2k/n（零自由参数）
# 预注册 PREREG_E2 sha256 cea6b0399c88c05f1b40dac4c7f3a2339ab3ee40e5a461b2605fa0793826ed57
d <- readRDS(file.path(Sys.getenv("DATA_DIR", "."), "analysis/A1/a1_attenuation.rds"))
tb <- d[[which(sapply(d, function(x) is.data.frame(x) && nrow(x)==9))[1]]]
N <- 45L   # 每处理组样本数（design_rhizo90.tsv 实测：6 园各 15，两组各 45）
tb$k <- tb$total_mislabeled/2
tb$frac <- tb$k/N
tb$pred <- ifelse(grepl("^A", tb$arm), 1 - 2*tb$frac, 1)   # B/C 不跨对比 ⇒ k_cross=0
tb$in_CI <- tb$pred >= tb$slope_lo & tb$pred <= tb$slope_hi
cat("=== 逐点检验（预测 vs 实测中位，5–95% 区间）===\n")
print(data.frame(arm=tb$arm, k=tb$k, pred=round(tb$pred,4), obs=round(tb$slope_med,4),
                 diff=round(tb$slope_med-tb$pred,4), lo=round(tb$slope_lo,4),
                 hi=round(tb$slope_hi,4), 预测落区间内=tb$in_CI), row.names=FALSE)
cat(sprintf("\n[代码统计|可信] 9 个条件中预测落在 5–95%% 区间内: %d/9\n", sum(tb$in_CI)))

A <- tb[grepl("^A", tb$arm),]
fit <- lm(slope_med ~ frac, data=A)
ci <- confint(fit)
cat("\n=== P1 回归：slope_med ~ k/n （预测 斜率=-2、截距=1）===\n")
cat(sprintf("  拟合斜率 %.4f  95%%CI [%.4f, %.4f]  → 覆盖 -2: %s\n",
    coef(fit)[2], ci[2,1], ci[2,2], ci[2,1] <= -2 && ci[2,2] >= -2))
cat(sprintf("  拟合截距 %.4f  95%%CI [%.4f, %.4f]  → 覆盖  1: %s\n",
    coef(fit)[1], ci[1,1], ci[1,2], ci[1,1] <= 1 && ci[1,2] >= 1))
cat(sprintf("  R² = %.5f\n", summary(fit)$r.squared))
cat("\n=== P2：不跨对比臂（B 同类型园 / C 园内）应恒为 1 ===\n")
BC <- tb[!grepl("^A", tb$arm),]
cat(sprintf("  6 个条件斜率: %s\n", paste(sprintf("%.4f", BC$slope_med), collapse=", ")))
cat(sprintf("  全部 95%% 区间覆盖 1: %s\n", all(BC$slope_lo <= 1 & BC$slope_hi >= 1)))
saveRDS(tb, file.path(file.path(Sys.getenv("DATA_DIR", "."), "project/_analysis/40_E2_test_20260904"),"e2_p1_result.rds"))
write.csv(tb, file.path(Sys.getenv("DATA_DIR", "."), "project/_analysis/40_E2_test_20260904/e2_p1_result.csv"), row.names=FALSE)
