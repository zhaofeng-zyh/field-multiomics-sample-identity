#!/usr/bin/Rscript
# 4.1 补充：E1 Δr 共同折口径（batch_only 在树级批次恒定的测试园 r 无定义，仅 2/6 折可算；
# 主表 Δr=各自可定义折的 Fisher-z 聚合差，此处补共同可定义折上的配对差，两口径并报）
a <- commandArgs(TRUE); arms <- strsplit(a[1],",")[[1]]
P <- file.path(Sys.getenv("DATA_DIR", "."), "project/_analysis/24_P4_4.1_4.2_20260902/out/p41")
fz <- function(r){ r <- r[!is.na(r)]; if(!length(r)) return(NA_real_); tanh(mean(atanh(pmin(pmax(r,-0.999999),0.999999)))) }
safe_r <- function(o,p){ if(length(o)<3||is.na(sd(p))||sd(p)<1e-12||sd(o)<1e-12||any(is.na(p))) NA_real_ else cor(o,p) }
out <- list()
for (arm in arms){
  PR <- read.delim(sprintf("%s/preds_%s.tsv",P,arm))
  E1 <- PR[PR$eval=="E1",]
  for (m in sort(unique(E1$module))){
    bo <- E1[E1$model=="batch_only" & E1$module==m,]
    rb <- sapply(split(bo,bo$fold), function(d) safe_r(d$y_obs,d$y_pred))
    common <- names(rb)[!is.na(rb)]
    for (mo in c("gGBLUP","metagBLUP","joint_BGLR")){
      Mo <- E1[E1$model==mo & E1$module==m & E1$fold %in% common,]
      rm_ <- sapply(split(Mo,Mo$fold), function(d) safe_r(d$y_obs,d$y_pred))
      out[[length(out)+1]] <- data.frame(arm=arm,module=m,model=mo,
        n_common_folds=length(common), r_model_common=fz(rm_), r_batch_common=fz(rb[common]),
        dr_common=fz(rm_)-fz(rb[common]))
    }
  }
}
O <- do.call(rbind,out)
write.table(O, file.path(P,"gain_E1_commonfolds.tsv"), sep="\t", quote=FALSE, row.names=FALSE)
s <- aggregate(dr_common~arm+model, O, median)
w <- do.call(rbind, lapply(split(O, list(O$arm,O$model)), function(d){
  if(!nrow(d)) return(NULL)
  wt <- tryCatch(wilcox.test(d$r_model_common, d$r_batch_common, paired=TRUE, exact=TRUE), error=function(e)NULL)
  data.frame(arm=d$arm[1], model=d$model[1], median_dr_common=median(d$dr_common,na.rm=TRUE),
             p_wilcox=ifelse(is.null(wt),NA,wt$p.value), n_modules=sum(!is.na(d$dr_common)))
}))
write.table(w, file.path(P,"gain_E1_commonfolds_wilcoxon.tsv"), sep="\t", quote=FALSE, row.names=FALSE)
cat(sprintf("[代码统计|可信] E1 共同折口径：%d 行；各臂中位Δr(common) —— %s\n", nrow(O),
  paste(sprintf("%s/%s=%.3f(p=%.3g)", w$arm, w$model, w$median_dr_common, w$p_wilcox), collapse="; ")))
