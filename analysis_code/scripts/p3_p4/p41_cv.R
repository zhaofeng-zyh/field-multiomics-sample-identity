#!/usr/bin/Rscript
# 冻结依据：CV防泄漏方案_冻结_20260828.md v3（树单位；E1=LOGO无园效应/E2=LOTO可含园；
#   折内嵌套构建：过滤阈/CLR参数/模块定义/核 全部训练折内估计，测试树仅投影；
#   7模型=null/garden-only(E2)/batch-only/garden+batch(E2)/gGBLUP/metagBLUP/联合BGLR；
#   BGLR 12000/2000/5；seed fold=20260901 BGLR=20260901；E1 baseline 前置门）
#   + 自实现 2 参数直接 REML 验证臂（逐拟合并行对照，全部落盘）
# 模块数冻结缺口（方法学 v1.1 未决项⬜）：实现层取 M=10；前 5 模块另作敏感性；报告全量披露
suppressMessages({library(rrBLUP); library(BGLR); library(parallel)})
stopifnot(R.version.string=="R version 4.6.1 (2026-06-24)")
stopifnot(as.character(packageVersion("rrBLUP"))=="4.6.3",
          as.character(packageVersion("BGLR"))=="1.1.4")

a <- commandArgs(TRUE)  # ncores arms nIter burnIn
NC <- as.integer(a[1]); ARMS <- strsplit(a[2],",")[[1]]
NITER <- as.integer(a[3]); BURN <- as.integer(a[4])
TAG <- if (NITER==12000L) "" else "_smoke"
SEED_FOLD <- 20260901L; SEED_BGLR <- 20260901L; MMOD <- 10L
P  <- file.path(Sys.getenv("DATA_DIR", "."), "project/_analysis/24_P4_4.1_4.2_20260902")
PR <- file.path(P,"out/prep"); O <- file.path(P,"out/p41")
dir.create(O, showWarnings=FALSE); dir.create(file.path(P,"out/bglr_tmp"), showWarnings=FALSE)

meta <- read.delim(file.path(PR,"tree_meta_pred.tsv"), check.names=FALSE)
met28 <- as.matrix(read.delim(file.path(PR,"met_tree28_intensity.tsv"), row.names=1, check.names=FALSE))
met29 <- as.matrix(read.delim(file.path(PR,"met_tree29_intensity.tsv"), row.names=1, check.names=FALSE))
comp  <- as.matrix(read.delim(file.path(PR,"comp_tree29.tsv"), row.names=1, check.names=FALSE))
ged   <- read.delim(file.path(PR,"geno_dosage71.tsv"), check.names=FALSE)
POS <- ged[,1:2]; DOS <- as.matrix(ged[,-(1:2)])
stopifnot(nrow(DOS)==5985, ncol(DOS)==71)

arm_def <- function(arm){
  if (arm=="main28")  { trees <- meta$tree[meta$n_met_main>0]; MET <- met28; zero<-"mr" }
  if (arm=="bl12_29") { trees <- meta$tree;                    MET <- met29; zero<-"mr" }
  if (arm=="dropN23") { trees <- meta$tree[meta$n_met_main>0 & meta$garden!="牛洛河"]; MET <- met28[, , drop=FALSE]; zero<-"mr" }
  if (arm=="pseudo28"){ trees <- meta$tree[meta$n_met_main>0]; MET <- met28; zero<-"pc" }
  MET <- MET[, trees, drop=FALSE]
  mm <- meta[match(trees, meta$tree),]
  list(trees=trees, MET=MET, zero=zero,
       garden=setNames(mm$garden, trees), batch=setNames(mm$batch_majority, trees))
}

build_modules <- function(MET, trn, ten){
  X <- MET[, trn, drop=FALSE]
  trmin <- suppressWarnings(apply(X,1,function(v) if(all(is.na(v))) NA_real_ else min(v,na.rm=TRUE)))
  keep <- !is.na(trmin); X <- X[keep,,drop=FALSE]; imp <- 0.5*trmin[keep]
  nafill <- function(Mm){ for(i in seq_len(nrow(Mm))){ na<-is.na(Mm[i,]); if(any(na)) Mm[i,na]<-imp[i] }; Mm }
  X <- nafill(X); Xte <- nafill(MET[keep, ten, drop=FALSE])
  L <- log2(X); Lte <- log2(Xte)
  mu <- rowMeans(L); sdv <- apply(L,1,sd); k2 <- sdv>1e-12
  Zs  <- (L[k2,,drop=F]-mu[k2])/sdv[k2]
  Zte <- (Lte[k2,,drop=F]-mu[k2])/sdv[k2]
  sv <- svd(t(Zs)); M2 <- min(MMOD, sum(sv$d>1e-8))
  Ld <- sv$v[,1:M2,drop=F]
  for (m in 1:M2) if (sum(Ld[,m])<0) Ld[,m] <- -Ld[,m]  # 折内符号规则：载荷和为正
  list(ytr=t(Zs)%*%Ld, yte=t(Zte)%*%Ld, M=M2,
       evr=round((sv$d^2/sum(sv$d^2))[1:M2],4), n_met=sum(k2))
}

build_Kmicro <- function(alln, trn, zero){
  C <- comp[, alln, drop=FALSE]; itr <- match(trn, alln)
  Ctr <- C[, itr, drop=FALSE]
  keep <- (rowMeans(Ctr>0)>=0.10) & (apply(Ctr,1,max)>=1e-5)
  S <- C[keep,,drop=FALSE]; S <- sweep(S,2,colSums(S),"/")
  for (j in seq_len(ncol(S))){
    x <- S[,j]; z <- x==0; d <- 0.5*min(x[x>0])
    if (zero=="mr"){ if(any(z)){ x[z]<-d; x[!z]<-x[!z]*(1-sum(z)*d)/sum(x[!z]) } }
    else { x <- x+d; x <- x/sum(x) }
    S[,j] <- x
  }
  Lg <- log(S); CLR <- sweep(Lg,2,colMeans(Lg),"-")
  X <- t(CLR); Xc <- sweep(X,2,colMeans(X[itr,,drop=F]),"-")
  G <- Xc%*%t(Xc); list(K=G/mean(diag(G)[itr]), n_bins=sum(keep))
}

build_Krna <- function(alln, trn){
  Dtr <- DOS[, trn, drop=FALSE]
  missr <- rowMeans(is.na(Dtr)); p <- rowMeans(Dtr,na.rm=TRUE)/2
  keep <- which(missr<=0.20 & !is.na(p) & pmin(p,1-p)>=0.05)
  Dimp <- Dtr[keep,,drop=FALSE]
  for (i in seq_len(nrow(Dimp))){ na<-is.na(Dimp[i,]); if(any(na)) Dimp[i,na]<-2*p[keep[i]] }
  o <- order(POS$chrom[keep], POS$pos[keep]); keep<-keep[o]; Dimp<-Dimp[o,,drop=F]
  sel <- logical(length(keep))
  for (i in seq_along(keep)){
    ok <- TRUE; js <- which(sel)
    for (j in rev(js)){
      if (POS$chrom[keep[j]]!=POS$chrom[keep[i]] || POS$pos[keep[i]]-POS$pos[keep[j]]>50000) break
      r2 <- suppressWarnings(cor(Dimp[i,],Dimp[j,]))^2
      if (!is.na(r2) && r2>0.8){ ok<-FALSE; break }
    }
    sel[i] <- ok
  }
  s <- keep[sel]; ps <- p[s]
  W <- sweep(DOS[s, alln, drop=FALSE],1,2*ps,"-"); W[is.na(W)]<-0
  G <- t(W)%*%W/(2*sum(ps*(1-ps))); itr <- match(trn, alln)
  list(K=G/mean(diag(G)[itr]), n_sites=length(s), n_prefilter=length(keep))
}

reml_ll2 <- function(y,X,K,Vu,Ve){
  V <- Vu*K + Ve*diag(length(y))
  ch <- tryCatch(chol(V), error=function(e) NULL); if(is.null(ch)) return(-1e10)
  Vi <- chol2inv(ch); XtVi <- crossprod(X,Vi); Wm <- XtVi%*%X
  cw <- tryCatch(chol(Wm), error=function(e) NULL); if(is.null(cw)) return(-1e10)
  b <- chol2inv(cw)%*%(XtVi%*%y); Viy <- Vi%*%y
  -0.5*(2*sum(log(diag(ch))) + 2*sum(log(diag(cw))) + sum(y*Viy)-sum(crossprod(X,Viy)*b))
}
reml2_direct <- function(y,X,K,extra_abs=NULL){
  vy <- var(y); best <- NULL
  starts <- lapply(list(c(.3,.7),c(.05,.95),c(.7,.3),c(.5,.5),c(.9,.1),c(.01,.99)), function(s) s*vy)
  if (!is.null(extra_abs)) starts <- c(starts, list(extra_abs))
  for (s in starts){
    o <- tryCatch(optim(log(pmax(s,1e-8)),
        function(lp){-reml_ll2(y,X,K,exp(lp[1]),exp(lp[2]))},
        method="L-BFGS-B", lower=log(1e-8), upper=log(50*max(vy,1e-8))), error=function(e)NULL)
    if(!is.null(o) && (is.null(best)||o$value<best$value)) best<-o
  }
  if(is.null(best)) return(NULL)
  list(Vu=exp(best$par[1]), Ve=exp(best$par[2]), ll=-best$value)
}
blup_pred <- function(y,Xtr,Xte,Ktrtr,Ktetr,Vu,Ve){
  V <- Vu*Ktrtr+Ve*diag(length(y))
  Vi <- chol2inv(chol(V)); XtVi <- crossprod(Xtr,Vi)
  b <- chol2inv(chol(XtVi%*%Xtr))%*%(XtVi%*%y)
  as.vector(Xte%*%b + Vu*Ktetr%*%(Vi%*%(y-Xtr%*%b)))
}

run_fold <- function(arm, A, ev, fid, trn, ten){
  gd <- A$garden; bt <- A$batch; alln <- c(trn,ten)
  mods <- build_modules(A$MET, trn, ten)
  km <- build_Kmicro(alln, trn, A$zero)
  kr <- build_Krna(alln, trn)
  itr <- seq_along(trn); ite <- length(trn)+seq_along(ten)
  df <- data.frame(tree=alln, garden=factor(gd[alln]), batch=factor(bt[alln]))
  fx <- if (ev=="E1") ~batch else ~garden+batch
  MM <- model.matrix(fx, df)
  Xtr <- MM[itr,,drop=F]; Xte <- MM[ite,,drop=F]
  rk_ok <- qr(Xtr)$rank==ncol(Xtr)
  preds <- list(); fitm <- list()
  for (m in seq_len(mods$M)){
    y <- mods$ytr[,m]; yob <- mods$yte[,m]; sdt <- sd(y)
    put <- function(model,yp,extra=NULL){
      preds[[length(preds)+1]] <<- data.frame(arm=arm,eval=ev,fold=fid,model=model,module=m,
        tree=ten,garden=gd[ten],y_obs=yob,y_pred=yp,sd_tr=sdt)
      fitm[[length(fitm)+1]] <<- data.frame(arm=arm,eval=ev,fold=fid,model=model,module=m,
        n_tr=length(trn),n_te=length(ten),n_sites=kr$n_sites,n_bins=km$n_bins,n_met=mods$n_met,
        Vu=ifelse(is.null(extra$Vu),NA,extra$Vu),Ve=ifelse(is.null(extra$Ve),NA,extra$Ve),
        verify_maxdiff=ifelse(is.null(extra$vd),NA,extra$vd),ll_gap=ifelse(is.null(extra$gap),NA,extra$gap),
        flag=ifelse(is.null(extra$flag),"",extra$flag))
    }
    put("null", rep(mean(y),length(ten)))
    lmp <- function(fml){
      dtr <- cbind(df[itr,],y=y)
      fit <- tryCatch(lm(fml,dtr), error=function(e)NULL)
      if(is.null(fit)) return(rep(NA_real_,length(ten)))
      tryCatch(predict(fit, newdata=df[ite,]), error=function(e)rep(NA_real_,length(ten)))
    }
    put("batch_only", if(length(unique(bt[trn]))>1) lmp(y~batch) else rep(mean(y),length(ten)),
        list(flag=if(length(unique(bt[trn]))>1)"" else "batch_constant_in_train"))
    if (ev=="E2"){
      put("garden_only", lmp(y~garden))
      put("garden_batch", lmp(y~garden+batch))
    }
    for (kn in c("gGBLUP","metagBLUP")){
      # rrBLUP mixed.solve 降为交叉验证臂（冒烟实测其 45/680 拟合停在 Vu→0 边界而内点似然更高，
      # 与 P3 sommer 静默发散同型；证据 logs/smoke_p41.log + 本表 ll_gap 列）
      K <- if(kn=="gGBLUP") kr$K else km$K
      Ktr <- K[itr,itr]; Kte <- K[ite,itr,drop=F]
      ms <- tryCatch(mixed.solve(y=y, X=Xtr, K=Ktr, method="REML"), error=function(e)NULL)
      dr <- reml2_direct(y,Xtr,Ktr, if(is.null(ms)) NULL else c(max(ms$Vu,1e-8),max(ms$Ve,1e-8)))
      if (is.null(dr)){ put(kn, rep(NA_real_,length(ten)), list(flag="directREML_fail")) }
      else {
        yp <- blup_pred(y,Xtr,Xte,Ktr,Kte,dr$Vu,dr$Ve)
        if (!is.null(ms)){
          ll_m <- reml_ll2(y,Xtr,Ktr,max(ms$Vu,1e-10),max(ms$Ve,1e-10))
          gap <- dr$ll - ll_m
          vd <- max(abs(yp - blup_pred(y,Xtr,Xte,Ktr,Kte,ms$Vu,ms$Ve)))
          fl <- if (gap > 0.01) "rrBLUP_suboptimal" else ""
        } else { gap <- NA_real_; vd <- NA_real_; fl <- "mixedsolve_fail" }
        put(kn, yp, list(Vu=dr$Vu,Ve=dr$Ve,vd=vd,gap=gap,flag=fl))
      }
    }
    # 联合 BGLR multi-kernel RKHS（冻结：12000/2000/5，seed 20260901）
    Kr <- kr$K; Km <- km$K
    yna <- c(y, rep(NA_real_, length(ten)))
    Xd <- MM[,-1,drop=F]
    saveat <- file.path(P,"out/bglr_tmp",sprintf("%s_%s_f%s_m%d%s_",arm,ev,gsub("[^A-Za-z0-9]","",fid),m,TAG))
    set.seed(SEED_BGLR)
    fm <- tryCatch(BGLR(y=yna, ETA=list(list(X=Xd,model="FIXED"),
            list(K=Kr,model="RKHS"),list(K=Km,model="RKHS")),
            nIter=NITER, burnIn=BURN, thin=5, saveAt=saveat, verbose=FALSE), error=function(e)NULL)
    if (is.null(fm)) put("joint_BGLR", rep(NA_real_,length(ten)), list(flag="BGLR_fail"))
    else put("joint_BGLR", fm$yHat[ite])
  }
  list(preds=do.call(rbind,preds), fitm=do.call(rbind,fitm),
       modinfo=data.frame(arm=arm,eval=ev,fold=fid,M=mods$M,n_met=mods$n_met,
                          evr=paste(mods$evr,collapse=","),rank_ok=rk_ok))
}

fz <- function(r){ r <- r[!is.na(r)]; if(!length(r)) return(NA_real_); tanh(mean(atanh(pmin(pmax(r,-0.999999),0.999999)))) }
safe_r <- function(o,p){ if(length(o)<3||is.na(sd(p))||sd(p)<1e-12||sd(o)<1e-12||any(is.na(p))) NA_real_ else cor(o,p) }

for (arm in ARMS){
  A <- arm_def(arm)
  gds <- sort(unique(A$garden))
  # E1 前置门（冻结 §5）：batch×garden 树级交叉表
  tab <- table(A$garden[A$trees], A$batch[A$trees])
  uniq_mark <- all(colSums(tab>0)==1)   # 每个 batch 水平只出现在一个园
  unseen <- sapply(gds, function(g){ te<-A$trees[A$garden[A$trees]==g]; tr<-setdiff(A$trees,te)
      !all(unique(A$batch[te]) %in% unique(A$batch[tr])) })
  pregate <- list(batch_x_garden=as.data.frame.matrix(tab), batch_uniquely_marks_garden=uniq_mark,
      any_fold_unseen_batch=any(unseen), E1_baseline=if(uniq_mark||any(unseen)) "null" else "batch_only")
  folds <- c(lapply(gds, function(g) list(ev="E1", fid=paste0("G_",g),
                te=A$trees[A$garden[A$trees]==g])),
             lapply(A$trees, function(t) list(ev="E2", fid=paste0("T_",t), te=t)))
  set.seed(SEED_FOLD)
  res <- mclapply(folds, function(f){
      trn <- setdiff(A$trees, f$te)
      tryCatch(run_fold(arm,A,f$ev,f$fid,trn,f$te), error=function(e) list(err=conditionMessage(e),fold=f$fid))
    }, mc.cores=NC, mc.preschedule=FALSE)
  errs <- Filter(function(x) !is.null(x$err), res)
  if (length(errs)) { print(errs); stop("fold 失败，停机") }
  PRD <- do.call(rbind, lapply(res,`[[`,"preds"))
  FTM <- do.call(rbind, lapply(res,`[[`,"fitm"))
  MDI <- do.call(rbind, lapply(res,`[[`,"modinfo"))
  write.table(PRD, file.path(O,sprintf("preds_%s%s.tsv",arm,TAG)), sep="\t", quote=F, row.names=F)
  write.table(FTM, file.path(O,sprintf("fitmeta_%s%s.tsv",arm,TAG)), sep="\t", quote=F, row.names=F)
  write.table(MDI, file.path(O,sprintf("modinfo_%s%s.tsv",arm,TAG)), sep="\t", quote=F, row.names=F)
  # ---- 指标 ----
  mets <- list()
  for (ev in unique(PRD$eval)) for (mo in unique(PRD$model[PRD$eval==ev])) for (m in sort(unique(PRD$module))){
    D <- PRD[PRD$eval==ev & PRD$model==mo & PRD$module==m,]
    if (!nrow(D)) next
    if (ev=="E1"){
      per <- do.call(rbind, lapply(split(D, D$fold), function(d) data.frame(
        unit=d$fold[1], r=safe_r(d$y_obs,d$y_pred),
        rmse=sqrt(mean(((d$y_obs-d$y_pred)/d$sd_tr)^2)), n=nrow(d))))
    } else {
      per <- do.call(rbind, lapply(split(D, D$garden), function(d) data.frame(
        unit=d$garden[1], r=safe_r(d$y_obs,d$y_pred),
        rmse=sqrt(mean(((d$y_obs-d$y_pred)/d$sd_tr)^2)), n=nrow(d))))
    }
    gc_r <- if (ev=="E2" && !any(is.na(D$y_pred))){
      oc <- D$y_obs - ave(D$y_obs, D$garden); pc <- D$y_pred - ave(D$y_pred, D$garden)
      if (sd(pc)>1e-12) cor(oc,pc) else NA_real_ } else NA_real_
    mets[[length(mets)+1]] <- data.frame(arm=arm,eval=ev,model=mo,module=m,
      r_agg=fz(per$r), n_units_r=sum(!is.na(per$r)), n_units=nrow(per),
      rmse_mean=mean(per$rmse,na.rm=TRUE), gc_pooled_r=gc_r,
      per_unit_r=paste(sprintf("%s:%.3f",per$unit,per$r),collapse=";"))
  }
  MET <- do.call(rbind, mets)
  write.table(MET, file.path(O,sprintf("metrics_%s%s.tsv",arm,TAG)), sep="\t", quote=F, row.names=F)
  # ---- Δr 与 Wilcoxon（E1 基线=前置门决定；E2 基线=garden_batch）----
  gains <- list(); wil <- list()
  for (ev in unique(MET$eval)){
    base <- if (ev=="E1") pregate$E1_baseline else "garden_batch"
    B <- MET[MET$eval==ev & MET$model==base,]
    for (mo in setdiff(unique(MET$model[MET$eval==ev]), base)){
      Mo <- MET[MET$eval==ev & MET$model==mo,]
      j <- merge(Mo, B, by=c("arm","eval","module"), suffixes=c("",".b"))
      j$dr <- j$r_agg - j$r_agg.b
      j$drmse <- j$rmse_mean - j$rmse_mean.b
      gains[[length(gains)+1]] <- j[,c("arm","eval","model","module","r_agg","r_agg.b","dr","rmse_mean","rmse_mean.b","drmse")]
      ok <- !is.na(j$dr)
      for (msub in list(c(1,10),c(1,5))){
        s <- ok & j$module>=msub[1] & j$module<=msub[2]
        if (sum(s)>=4){
          wt <- tryCatch(wilcox.test(j$r_agg[s], j$r_agg.b[s], paired=TRUE, exact=TRUE), error=function(e)NULL)
          wr <- tryCatch(wilcox.test(j$rmse_mean[s], j$rmse_mean.b[s], paired=TRUE, exact=TRUE), error=function(e)NULL)
          wil[[length(wil)+1]] <- data.frame(arm=arm,eval=ev,model=mo,baseline=base,
            modules=paste0("1-",msub[2]), n_modules=sum(s),
            median_dr=median(j$dr[s]), p_wilcox_r=ifelse(is.null(wt),NA,wt$p.value),
            median_drmse=median(j$drmse[s]), p_wilcox_rmse=ifelse(is.null(wr),NA,wr$p.value))
        }
      }
    }
  }
  GA <- do.call(rbind,gains); WI <- do.call(rbind,wil)
  write.table(GA, file.path(O,sprintf("gain_%s%s.tsv",arm,TAG)), sep="\t", quote=F, row.names=F)
  write.table(WI, file.path(O,sprintf("wilcoxon_%s%s.tsv",arm,TAG)), sep="\t", quote=F, row.names=F)
  # 机械判读（Y9 口径：一律探索性候选，不作确认性结论）
  mech <- lapply(c("gGBLUP","metagBLUP","joint_BGLR"), function(mo){
    sapply(c("E1","E2"), function(ev){
      w <- WI[WI$eval==ev & WI$model==mo & WI$modules=="1-10",]
      if(!nrow(w)) return("NA")
      sprintf("median_dr=%.4f;p=%.4g;exceeds=%s", w$median_dr, w$p_wilcox_r,
              ifelse(!is.na(w$median_dr)&&!is.na(w$p_wilcox_r)&&w$median_dr>0&&w$p_wilcox_r<0.05,"YES","NO"))
    })
  })
  names(mech) <- c("gGBLUP","metagBLUP","joint_BGLR")
  sm <- list(arm=arm, node=as.character(Sys.info()["nodename"]), R=R.version.string,
    rrBLUP="4.6.3", BGLR="1.1.4", nIter=NITER, burnIn=BURN, thin=5,
    seed_fold=SEED_FOLD, seed_bglr=SEED_BGLR, M_modules=MMOD,
    time_cst=format(Sys.time(), tz="Asia/Shanghai","%F %T CST"),
    n_trees=length(A$trees), gardens=as.list(table(A$garden[A$trees])),
    pregate=pregate,
    crosscheck_pred_maxdiff=max(FTM$verify_maxdiff, na.rm=TRUE),
    crosscheck_n_pred_gt_1e3=sum(FTM$verify_maxdiff>1e-3, na.rm=TRUE),
    ll_gap_min=min(FTM$ll_gap, na.rm=TRUE), ll_gap_max=max(FTM$ll_gap, na.rm=TRUE),
    n_rrBLUP_suboptimal=sum(FTM$flag=="rrBLUP_suboptimal"),
    directREML_never_worse=all(FTM$ll_gap > -1e-4, na.rm=TRUE),
    n_fit_flags=sum(FTM$flag!=""),
    mechanical_readout_exploratory_only=mech,
    wording="Y9 已触发：以上 exceeds 判读仅为探索性候选证据，不得作确认性机制/泛化结论；门槛4=强混杂+PC1单轴警戒，解读须在园-遗传强混杂前提下")
  writeLines(jsonlite::toJSON(sm, auto_unbox=TRUE, pretty=TRUE, digits=6, dataframe="rows"),
             file.path(O,sprintf("summary_%s%s.json",arm,TAG)))
  cat(sprintf("[代码统计|可信] %s%s: folds=%d preds=%d 模型=%s E1基线=%s ll_gap[min,max]=[%.3g,%.3g] rrBLUP次优=%d directREML不劣=%s\n",
    arm, TAG, length(folds), nrow(PRD), paste(sort(unique(PRD$model)),collapse="/"),
    pregate$E1_baseline, min(FTM$ll_gap,na.rm=TRUE), max(FTM$ll_gap,na.rm=TRUE),
    sum(FTM$flag=="rrBLUP_suboptimal"), all(FTM$ll_gap > -1e-4, na.rm=TRUE)))
}
