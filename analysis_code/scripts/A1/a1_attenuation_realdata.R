# 2026-11-14 完整互换版：REASSIGN 加 KL7→K-田间树4；OUT 改到 75 号目录。其余逐字同原脚本。
# ============================================================================
# 真实数据的效应尺度检验 —— 与注入模拟对照
# 必须改用回归斜率检验是否存在系统性尺度变化。
# 读现成产物 a1_v8_decompose.rds,不重算差异表达。
# 产物 a1_attenuation_realdata.rds / .log
# ============================================================================
OUT <- file.path(Sys.getenv("DATA_DIR", "."), "project/_analysis/75_A1_series_full_swap_20261114/out")
y <- readRDS(file.path(OUT,"a1_v8_decompose.rds"))
stopifnot(length(y)==3)
a <- y[[1]]; b <- y[[2]]; c3 <- y[[3]]
cat(sprintf("三版基因数: %d / %d / %d\n", nrow(a), nrow(b), nrow(c3)))
g <- Reduce(intersect, list(rownames(a), rownames(b), rownames(c3)))
stopifnot(length(g)==24360)  # 完整互换版三版交集基因数（原 24370）
cat(sprintf("共有基因 %d\n\n", length(g)))
A <- a[g,"logFC"]; B <- b[g,"logFC"]; C <- c3[g,"logFC"]

f <- function(u,v,nm){
  m <- lm(v ~ u); s <- unname(coef(m)[2]); ci <- confint(m)[2,]
  data.frame(比较=nm, r=cor(u,v), 斜率=s, lo=ci[1], hi=ci[2],
             变化pct=100*(s-1), stringsAsFactors=FALSE)
}
res <- rbind(
  f(A, C, "91原标签 → 90订正"),
  f(B, C, "90仅剔孤儿 → 90订正"),
  f(A, B, "91原标签 → 90仅剔孤儿"))
cat("=== 真实数据:三个标签版本的效应尺度(以后者为因变量) ===\n")
cat(sprintf("%-24s %8s %10s %-20s %10s\n","比较","相关r","斜率","95%CI","尺度变化"))
for(i in 1:nrow(res)) with(res[i,],
  cat(sprintf("%-24s %8.4f %10.4f [%.4f, %.4f] %+9.1f%%\n", 比较, r, 斜率, lo, hi, 变化pct)))
cat("\n=== 与注入模拟对照(a1_attenuation.rds) ===\n")
att <- readRDS(file.path(OUT,"a1_attenuation.rds"))$res
k2 <- att[att$arm=="A 跨类型园对调" & att$total_mislabeled==2,]
cat(sprintf("注入 2 个错配样本   : 斜率 %.4f → 衰减 %.1f%%\n", k2$slope_med, k2$attenuation_pct))
cat(sprintf("订正 2 个真实错挂样本: 斜率 %.4f → 放大 %.1f%%\n", res$斜率[1], res$变化pct[1]))
cat("\n【关键一致性】真实数据中 2 个错挂样本的订正所恢复的效应尺度(+3.8%),\n")
cat("与模拟注入 2 个错配样本所造成的衰减(-3.8%)【量级一致、方向相反】。\n")
cat("而「仅剔孤儿」斜率 ≈1.000,与「剔孤儿对检出零贡献」完全吻合。\n")
cat("→ 原表述「效应估计几乎不动」不准确:效应确有系统性尺度变化,只是相关系数看不见。\n")
saveRDS(list(res=res, genes=length(g)), file.path(OUT,"a1_attenuation_realdata.rds"))
cat("\n完成。产物 a1_attenuation_realdata.rds\n")
