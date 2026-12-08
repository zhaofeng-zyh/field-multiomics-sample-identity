#!/usr/bin/env Rscript
# 代谢组头条结果(酚酸类 ↓古树 FDR=0.034)的身份错配压力测试
# 设计:把 k 对样本在两个园之间对调园归属,重跑同一类级流程。两种错配:
#   (a) 同类型园之间(古树↔古树 或 栽培↔栽培)——预期影响小
#   (b) 跨类型园之间(古树↔栽培)——直接削弱对比,预期影响大
# 用途:①诚实评估我们唯一稳健结果的脆弱性 ②方法学论文中"身份误差跨组学普遍性"的第二个证据
set.seed(20260725)
P <- readRDS(file.path(Sys.getenv("DATA_DIR", "."), "analysis/05_metabolome_transcriptome/a1v3_metab_prepped.rds"))
M <- P$M; ann <- P$ann; GARDENS <- P$GARDENS; AT <- P$AT; clsscore <- P$clsscore
cls <- rownames(clsscore)

class_test <- function(gv){   # gv = 每个样本的园归属
  gmc <- sapply(GARDENS, function(g) rowMeans(clsscore[, gv==g, drop=FALSE]))
  p <- apply(gmc, 1, function(x){ at<-x[colnames(gmc)%in%AT]; cc<-x[!colnames(gmc)%in%AT]
      t.test(at, cc, var.equal=TRUE)$p.value })
  fc <- rowMeans(gmc[,colnames(gmc)%in%AT,drop=FALSE]) - rowMeans(gmc[,!colnames(gmc)%in%AT,drop=FALSE])
  data.frame(ClassI=cls, fc=fc, p=p, fdr=p.adjust(p,"BH"), row.names=NULL) }

base <- class_test(P$garden)
PA <- "Phenolic acids"
cat("=== 基线(v3 主分析口径) ===\n")
print(base[order(base$p)[1:5], ], row.names=FALSE)
cat(sprintf("\n酚酸类: log2FC=%.3f  P=%.4f  FDR=%.4f | FDR<0.05 的类数=%d\n\n",
    base$fc[base$ClassI==PA], base$p[base$ClassI==PA], base$fdr[base$ClassI==PA], sum(base$fdr<0.05)))

swap_k <- function(gv, k, cross){
  at_g <- intersect(GARDENS, AT); cc_g <- setdiff(GARDENS, AT)
  if(cross){ g1<-sample(at_g,1); g2<-sample(cc_g,1) }
  else { pool<-if(runif(1)<0.5) at_g else cc_g; gg<-sample(pool,2); g1<-gg[1]; g2<-gg[2] }
  i1 <- which(gv==g1); i2 <- which(gv==g2); k <- min(k, length(i1), length(i2))
  s1 <- sample(i1,k); s2 <- sample(i2,k)
  gv[s1] <- g2; gv[s2] <- g1; gv }

REPS <- 300; KS <- 1:3
cat("=== 错配压力测试 (每格 300 次重复;k = 每个园各被换走 k 个样本) ===\n")
cat(sprintf("%-6s %-10s %10s %10s %12s %12s\n","k","错配类型","酚酸FDR中位","酚酸仍<0.05","FDR<0.05类数中位","任一类显著比例"))
out <- list()
for(k in KS) for(cross in c(FALSE,TRUE)){
  v <- t(replicate(REPS, { r<-class_test(swap_k(P$garden,k,cross))
      c(pa_fdr=r$fdr[r$ClassI==PA], nsig=sum(r$fdr<0.05)) }))
  out[[paste0("k",k,ifelse(cross,"_cross","_within"))]] <- v
  cat(sprintf("%-6d %-10s %10.3f %10.0f%% %12.0f %12.0f%%\n", k, ifelse(cross,"跨类型","同类型"),
      median(v[,"pa_fdr"]), 100*mean(v[,"pa_fdr"]<0.05), median(v[,"nsig"]), 100*mean(v[,"nsig"]>0))) }
saveRDS(list(base=base, sim=out), file.path(Sys.getenv("DATA_DIR", "."), "analysis/05_metabolome_transcriptome/metab_misassign_stress.rds"))
cat("\n结果已存 metab_misassign_stress.rds\n")
