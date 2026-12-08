#!/usr/bin/Rscript
# W2 独立重算：4.1 预测增益（E1/E2 全臂全模型）——只读 preds_*.tsv，自写指标实现
# 定义来源：CV防泄漏方案_冻结_20260828.md §5（现查原文，非转抄）
P <- file.path(Sys.getenv("DATA_DIR", "."), "project/_analysis/76_host_genetics_full_swap_20261114/mirror/_analysis/24_P4_4.1_4.2_20260902")
arms <- c("main28","bl12_29","dropN23","pseudo28")
fz_w2 <- function(r){ r <- r[is.finite(r)]; if(!length(r)) return(NA_real_)
  tanh(mean(atanh(pmin(pmax(r,-0.999999),0.999999)))) }
r_w2 <- function(o,p){ if(length(o)<3) return(NA_real_)
  if(any(!is.finite(p))||sd(p)<1e-12||sd(o)<1e-12) return(NA_real_); cor(o,p) }
out <- list(); permod <- list()
for (arm in arms){
  D <- read.delim(file.path(P,"out/p41",sprintf("preds_%s.tsv",arm)), check.names=FALSE)
  for (ev in c("E1","E2")){
    base <- if(ev=="E1") "batch_only" else "garden_batch"
    Dv <- D[D$eval==ev,]
    mods <- sort(unique(Dv$module)); mlist <- unique(Dv$model)
    # 每模型×模块：单位=E1 折 / E2 园；r 聚合=Fisher-z
    agg <- array(NA_real_, dim=c(length(mlist),length(mods)),
                 dimnames=list(mlist,mods))
    gcr <- agg
    for (mo in mlist) for (m in mods){
      d <- Dv[Dv$model==mo & Dv$module==m,]
      if(!nrow(d)) next
      un <- if(ev=="E1") d$fold else d$garden
      rs <- sapply(split(seq_len(nrow(d)),un), function(ix) r_w2(d$y_obs[ix],d$y_pred[ix]))
      agg[mo,as.character(m)] <- fz_w2(rs)
      if (ev=="E2" && all(is.finite(d$y_pred))){
        oc <- d$y_obs - ave(d$y_obs,d$garden); pc <- d$y_pred - ave(d$y_pred,d$garden)
        gcr[mo,as.character(m)] <- if(sd(pc)>1e-12) cor(oc,pc) else NA_real_
      }
    }
    for (mo in setdiff(mlist,base)){
      dr <- agg[mo,]-agg[base,]
      okm <- is.finite(dr)
      p10 <- if(sum(okm)>=4) wilcox.test(agg[mo,okm],agg[base,okm],paired=TRUE,exact=TRUE)$p.value else NA
      out[[length(out)+1]] <- data.frame(arm=arm,eval=ev,model=mo,baseline=base,
        n_mod=sum(okm), median_dr=unname(median(dr[okm])), p_wilcox=unname(p10),
        med_r=unname(median(agg[mo,okm])), med_r_base=unname(median(agg[base,okm])),
        med_gc=unname(median(gcr[mo,],na.rm=TRUE)), med_gc_base=unname(median(gcr[base,],na.rm=TRUE)))
    }
    permod[[length(permod)+1]] <- data.frame(arm=arm,eval=ev,
      model=rep(rownames(agg),ncol(agg)), module=rep(mods,each=nrow(agg)),
      r_agg_w2=as.vector(agg), gc_w2=as.vector(gcr))
  }
}
O <- do.call(rbind,out); PM <- do.call(rbind,permod)
write.table(O, file.path(P,"_复核/w2_pred_gains.tsv"), sep="\t", quote=FALSE, row.names=FALSE)
write.table(PM, file.path(P,"_复核/w2_pred_permodule.tsv"), sep="\t", quote=FALSE, row.names=FALSE)
cat("[W2代码统计|可信] 行数=",nrow(O),"\n")
print(O[O$eval=="E1" & O$model %in% c("gGBLUP","metagBLUP","joint_BGLR"),], digits=4)
print(O[O$eval=="E2" & O$model %in% c("gGBLUP","metagBLUP","joint_BGLR"),], digits=4)
# 与 Z 的 wilcoxon 表逐项对比（1-10 模块行）
cmp <- list()
for (arm in arms){
  W <- read.delim(file.path(P,"out/p41",sprintf("wilcoxon_%s.tsv",arm)))
  W <- W[W$modules=="1-10",]
  for(i in seq_len(nrow(W))){
    mine <- O[O$arm==arm & O$eval==W$eval[i] & O$model==W$model[i],]
    cmp[[length(cmp)+1]] <- data.frame(arm=arm,eval=W$eval[i],model=W$model[i],
      dr_Z=W$median_dr[i], dr_W2=mine$median_dr, d_dr=abs(W$median_dr[i]-mine$median_dr),
      p_Z=W$p_wilcox_r[i], p_W2=mine$p_wilcox, d_p=abs(W$p_wilcox_r[i]-mine$p_wilcox))
  }
}
CM <- do.call(rbind,cmp)
write.table(CM, file.path(P,"_复核/w2_vs_Z_wilcoxon.tsv"), sep="\t", quote=FALSE, row.names=FALSE)
cat("[W2代码统计|可信] 对比行=",nrow(CM)," max|d_dr|=",max(CM$d_dr)," max|d_p|=",max(CM$d_p),"\n")
# E2 main28 基线 LOO 伪影与辅指标数值
D <- read.delim(file.path(P,"out/p41/preds_main28.tsv"), check.names=FALSE)
d <- D[D$eval=="E2" & D$model=="garden_batch",]
med_gb <- median(sapply(1:10, function(m){ dd<-d[d$module==m,]
  fz_w2(sapply(split(seq_len(nrow(dd)),dd$garden),function(ix) r_w2(dd$y_obs[ix],dd$y_pred[ix])))}))
dg <- D[D$eval=="E2" & D$model=="gGBLUP",]
med_gg <- median(sapply(1:10, function(m){ dd<-dg[dg$module==m,]
  fz_w2(sapply(split(seq_len(nrow(dd)),dd$garden),function(ix) r_w2(dd$y_obs[ix],dd$y_pred[ix])))}))
cat(sprintf("[W2代码统计|可信] E2 main28 主指标中位: garden_batch=%.4f gGBLUP=%.4f\n",med_gb,med_gg))
