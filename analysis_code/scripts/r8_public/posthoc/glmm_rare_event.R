#!/usr/bin/env Rscript
# E1 事后稳健性检查（post hoc，**不在冻结的预注册范围内**）。
#
#   合并 0.73% 高于粗率 0.426%。需要回答"这个抬升是不是校正造成的"。
#   故用不加连续性校正、直接对计数建模的 binomial GLMM 做一次针对性复核。
#
# 模型：k_j ~ Binomial(n_j, p_j)，logit(p_j) = mu + u_j，u_j ~ N(0, tau^2)
#   零事件项目**保留**并直接进入似然，不做任何校正。
#   报 expit(mu) = 模型中"典型项目"的概率，**不是按 run 加权的粗率**，两者不可混称。
#
# 同时跑三个口径，因为 run 级命中并非彼此独立：
#   run   —— 预注册口径（12 命中）
#   group —— 按 (项目, 自身组) 去重（9 个事件）
#   dir   —— 按 (项目, 自身组→最佳他组) 去重（10 个定向事件）
suppressPackageStartupMessages({library(lme4)})
args <- commandArgs(trailingOnly=TRUE)
infile <- args[1]; outfile <- args[2]
d <- read.delim(infile, stringsAsFactors=FALSE)
stopifnot(all(c("bioproject","n","k_run","k_group","k_dir") %in% names(d)))

fit_one <- function(k, n, tag){
  ok <- n > 0
  dd <- data.frame(k=k[ok], n=n[ok], proj=factor(d$bioproject[ok]))
  crude <- sum(dd$k)/sum(dd$n)
  m <- tryCatch(
    glmer(cbind(k, n-k) ~ 1 + (1|proj), data=dd, family=binomial,
          control=glmerControl(optimizer="bobyqa", optCtrl=list(maxfun=2e5))),
    error=function(e) e, warning=function(w) w)
  if (inherits(m,"condition")) {
    return(data.frame(scale=tag, k=sum(dd$k), n=sum(dd$n), crude_pct=100*crude,
                      glmm_pct=NA, lo_pct=NA, hi_pct=NA, tau2=NA, ci_method="FAILED",
                      note=paste0("glmer 未收敛/报错: ", conditionMessage(m))))
  }
  mu <- fixef(m)[[1]]
  tau2 <- as.numeric(VarCorr(m)$proj[1,1])
  ci <- tryCatch(suppressMessages(suppressWarnings(confint(m, parm="(Intercept)", method="profile"))),
                 error=function(e) NULL)
  meth <- "profile"
  if (is.null(ci) || any(!is.finite(ci))) {
    se <- sqrt(vcov(m)[1,1]); ci <- matrix(c(mu-1.96*se, mu+1.96*se), nrow=1); meth <- "Wald(profile 不可用)"
  }
  ex <- function(x) 100/(1+exp(-x))
  data.frame(scale=tag, k=sum(dd$k), n=sum(dd$n), crude_pct=100*crude,
             glmm_pct=ex(mu), lo_pct=ex(ci[1,1]), hi_pct=ex(ci[1,2]),
             tau2=tau2, ci_method=meth,
             note=if (tau2 < 1e-8) "tau^2 落在边界 0（少项目少事件下常见，如实报告）" else "")
}
res <- rbind(fit_one(d$k_run, d$n, "run（预注册口径）"),
             fit_one(d$k_group, d$n, "group（按项目+自身组去重）"),
             fit_one(d$k_dir,  d$n, "directed（按项目+组→他组去重）"))
write.table(res, outfile, sep="\t", row.names=FALSE, quote=FALSE)
cat("[代码统计|可信] GLMM 完成，三个口径：\n"); print(res, row.names=FALSE)
