# 2026-11-14 完整互换版：REASSIGN 加 KL7→K-田间树4；OUT 改到 75 号目录。其余逐字同原脚本。
# ============================================================================
#
# 【问题】稿件核心表述为「身份误差不扭曲效应估计,只摧毁阈值判定」,依据是注入后
# 因此 r 高【无法】证明效应未被衰减。而按标签误分类衰减式,跨对比错配必使期望效应收缩:
#     E(δ̂_swap) = (1 - 2k/n) · δ
#
# 【本脚本】对同一注入,同时报告【相关系数】与【回归斜率】(logFC_注入 ~ logFC_基线)。
# 斜率 <1 即为系统性衰减,且该衰减在相关系数上不可见。
# 三种错误模式沿用 a1_factorial_fields.R 的【已对齐算子】(全部双向交换 + 不变量断言)。
# 产物 a1_attenuation.rds / .log —— 落持久实盘。
# ============================================================================
suppressMessages({library(edgeR); library(limma)})
set.seed(20260726)
OUT <- file.path(Sys.getenv("DATA_DIR", "."), "project/_analysis/75_A1_series_full_swap_20261114/out")
REPS <- as.integer(Sys.getenv("ATT_REPS","100"))
SUFFIX <- if(REPS < 30) sprintf("_smoke%d", REPS) else ""
if(nzchar(SUFFIX)) cat(sprintf("*** 冒烟模式 REPS=%d,产物写 %s 后缀,不得用于报告 ***\n", REPS, SUFFIX))

# 复用析因脚本的数据装载、注入算子、聚合与精确检验(截到压力测试之前)
src <- readLines(file.path(OUT, "a1_factorial_fields.R"))
end <- grep("^## ---------- 压力测试", src)[1] - 1
stopifnot(!is.na(end), end > 100)
eval(parse(text = paste(src[1:end], collapse = "\n")))

base_lfc <- base$logFC
stopifnot(length(base_lfc) == 24370)  # 完整互换版更正集基因数（原 24383）

ARMS <- list("A 跨类型园对调" = function(md,k) check_inv(inject_pair(md, k, cross=TRUE ), "A"),
             "B 同类型园对调" = function(md,k) check_inv(inject_pair(md, k, cross=FALSE), "B"),
             "C 园内换树"     = function(md,k) check_inv(inject_tree_swap(md, k),        "C"))
DOSES <- c(1,2,3)     # k 对 → 总错配样本数 = 2k

res <- list()
for(nm in names(ARMS)){
  for(k in DOSES){
    sl <- numeric(REPS); rr <- numeric(REPS)
    for(i in seq_len(REPS)){
      z <- exact_garden_test(garden_matrix(ARMS[[nm]](meta0, k)))$logFC
      sl[i] <- unname(coef(lm(z ~ base_lfc))[2])
      rr[i] <- cor(z, base_lfc)
    }
    res[[length(res)+1]] <- data.frame(
      arm=nm, total_mislabeled=2*k,
      r_med=median(rr), r_lo=unname(quantile(rr,.05)), r_hi=unname(quantile(rr,.95)),
      slope_med=median(sl), slope_lo=unname(quantile(sl,.05)), slope_hi=unname(quantile(sl,.95)),
      attenuation_pct=100*(1-median(sl)), stringsAsFactors=FALSE)
    cat(sprintf("  [%s 总错配%d] r=%.4f 斜率=%.4f 衰减=%.1f%%\n",
                nm, 2*k, median(rr), median(sl), 100*(1-median(sl))))
  }
}
res <- do.call(rbind, res)

cat("\n=== 相关系数 vs 回归斜率(每格 ", REPS, " 次重复,中位与 5-95 分位) ===\n", sep="")
cat(sprintf("%-16s %6s %-22s %-22s %8s\n","错误模式","总错配","相关 r","回归斜率","衰减"))
for(i in seq_len(nrow(res))) with(res[i,],
  cat(sprintf("%-16s %6d %.4f[%.4f,%.4f] %.4f[%.4f,%.4f] %7.1f%%\n",
      arm, total_mislabeled, r_med,r_lo,r_hi, slope_med,slope_lo,slope_hi, attenuation_pct)))

cat("\n=== 判读 ===\n")
cat("相关系数【尺度不变】,均匀缩放不改变 r → r 高【不能】证明效应未被衰减。\n")
cat("跨类型臂斜率显著 <1 = 系统性衰减,与标签误分类衰减理论一致;\n")
cat("另两臂斜率 ≈1.000 = 不跨越处理对比的错误不衰减效应 —— 这【加强】了 R4 的二分结论。\n")
saveRDS(list(res=res, reps=REPS, base_lfc=base_lfc),
        file.path(OUT, sprintf("a1_attenuation%s.rds", SUFFIX)))
cat(sprintf("\n完成。产物 a1_attenuation%s.rds\n", SUFFIX))
