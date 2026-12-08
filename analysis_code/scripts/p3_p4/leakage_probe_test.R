#!/usr/bin/Rscript
# 泄漏探针（测试脚本，验证 4.1 实现的折内嵌套构建）：
# 把某 E1 折的【测试树】代谢/组成/基因型数据整体扰动后重建模块载荷与两核，
# 断言：训练块 (K[tr,tr]) 与训练模块得分逐位不变；测试块必须改变（阳性对照）。
P <- file.path(Sys.getenv("DATA_DIR", "."), "project/_analysis/24_P4_4.1_4.2_20260902")
PR <- file.path(P,"out/prep")
meta <- read.delim(file.path(PR,"tree_meta_pred.tsv"), check.names=FALSE)
met28 <- as.matrix(read.delim(file.path(PR,"met_tree28_intensity.tsv"), row.names=1, check.names=FALSE))
comp  <- as.matrix(read.delim(file.path(PR,"comp_tree29.tsv"), row.names=1, check.names=FALSE))
ged   <- read.delim(file.path(PR,"geno_dosage71.tsv"), check.names=FALSE)
POS <- ged[,1:2]; DOS0 <- as.matrix(ged[,-(1:2)])
trees <- meta$tree[meta$n_met_main>0]
gd <- setNames(meta$garden[match(trees,meta$tree)], trees)
ten <- trees[gd[trees]=="景迈"]; trn <- setdiff(trees, ten); alln <- c(trn,ten)

build_all <- function(MET, CMP, DOS){
  # 模块
  X <- MET[, trn]; trmin <- suppressWarnings(apply(X,1,function(v) if(all(is.na(v))) NA_real_ else min(v,na.rm=TRUE)))
  keep <- !is.na(trmin); X<-X[keep,,drop=F]; imp<-0.5*trmin[keep]
  for(i in seq_len(nrow(X))){na<-is.na(X[i,]); if(any(na)) X[i,na]<-imp[i]}
  L <- log2(X); mu<-rowMeans(L); sdv<-apply(L,1,sd); k2<-sdv>1e-12
  Zs <- (L[k2,,drop=F]-mu[k2])/sdv[k2]
  sv <- svd(t(Zs)); Ld <- sv$v[,1:10]
  for(m in 1:10) if(sum(Ld[,m])<0) Ld[,m]<--Ld[,m]
  ytr <- t(Zs)%*%Ld
  # K_micro（mr）
  C <- CMP[, alln]; itr <- match(trn, alln); Ctr <- C[,itr]
  kp <- (rowMeans(Ctr>0)>=0.10)&(apply(Ctr,1,max)>=1e-5)
  S <- C[kp,]; S <- sweep(S,2,colSums(S),"/")
  for (j in seq_len(ncol(S))){ x<-S[,j]; z<-x==0; d<-0.5*min(x[x>0])
    if(any(z)){x[z]<-d; x[!z]<-x[!z]*(1-sum(z)*d)/sum(x[!z])}; S[,j]<-x }
  Lg<-log(S); CLR<-sweep(Lg,2,colMeans(Lg),"-"); Xm<-t(CLR)
  Xc<-sweep(Xm,2,colMeans(Xm[itr,,drop=F]),"-"); G<-Xc%*%t(Xc); Km<-G/mean(diag(G)[itr])
  # K_rna
  Dtr <- DOS[, trn]; missr<-rowMeans(is.na(Dtr)); p<-rowMeans(Dtr,na.rm=TRUE)/2
  kg <- which(missr<=0.20 & !is.na(p) & pmin(p,1-p)>=0.05)
  Di <- Dtr[kg,]; for(i in seq_len(nrow(Di))){na<-is.na(Di[i,]); if(any(na)) Di[i,na]<-2*p[kg[i]]}
  o<-order(POS$chrom[kg],POS$pos[kg]); kg<-kg[o]; Di<-Di[o,]
  sel<-logical(length(kg))
  for (i in seq_along(kg)){ ok<-TRUE
    for (j in rev(which(sel))){
      if (POS$chrom[kg[j]]!=POS$chrom[kg[i]] || POS$pos[kg[i]]-POS$pos[kg[j]]>50000) break
      r2<-suppressWarnings(cor(Di[i,],Di[j,]))^2; if(!is.na(r2)&&r2>0.8){ok<-FALSE;break} }
    sel[i]<-ok }
  s<-kg[sel]; ps<-p[s]
  W<-sweep(DOS[s,alln],1,2*ps,"-"); W[is.na(W)]<-0
  Gr<-t(W)%*%W/(2*sum(ps*(1-ps))); Kr<-Gr/mean(diag(Gr)[match(trn,alln)])
  list(ytr=ytr, Km=Km, Kr=Kr, itr=itr)
}
b0 <- build_all(met28[,trees], comp, DOS0)
# 扰动测试树（景迈 5 树）的三层数据
met_p <- met28[,trees]; met_p[,ten] <- met_p[,ten]*1.7 + 12345
comp_p <- comp; comp_p[,ten] <- comp_p[sample(nrow(comp)),ten]  # 行乱序（列内仍为合法组成）
set.seed(1); DOS_p <- DOS0; DOS_p[,ten] <- apply(DOS_p[,ten],2,function(x) sample(x))
b1 <- build_all(met_p, comp_p, DOS_p)
itr <- b0$itr
a1 <- identical(b0$ytr, b1$ytr)
a2 <- isTRUE(all.equal(b0$Km[itr,itr], b1$Km[itr,itr], tolerance=0))
a3 <- isTRUE(all.equal(b0$Kr[itr,itr], b1$Kr[itr,itr], tolerance=0))
ite <- setdiff(seq_along(alln), itr)
pos1 <- max(abs(b0$Km[ite,itr]-b1$Km[ite,itr]))>1e-8   # 阳性对照：测试块必须变
pos2 <- max(abs(b0$Kr[ite,itr]-b1$Kr[ite,itr]))>1e-8
cat(sprintf("[代码统计|可信] 泄漏探针：训练模块得分不变=%s 训练K_micro块不变=%s 训练K_rna块不变=%s | 阳性对照(测试块确变)=%s/%s => %s\n",
  a1,a2,a3,pos1,pos2, if(a1&&a2&&a3&&pos1&&pos2) "PASS" else "FAIL"))
stopifnot(a1,a2,a3,pos1,pos2)
