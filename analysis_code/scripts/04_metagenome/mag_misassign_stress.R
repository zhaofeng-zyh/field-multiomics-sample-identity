#!/usr/bin/env Rscript
# 宏基因组(5611 MAG × 108 样)身份错配压力测试
# 测两类效应对错配的耐受度:①园效应(R²=0.53,强) ②古树vs栽培型(混杂/边缘)
# 距离矩阵不随标签变,故只需重算 PERMANOVA —— 快。
suppressMessages(library(vegan))
set.seed(20260725)
MAG <- file.path(Sys.getenv("DATA_DIR", "."), "mag_delivery/MAG/MAGs.abundance.csv")
d <- read.csv(MAG, check.names=FALSE, row.names=1); A <- as.matrix(d)
s <- colnames(A)
g1 <- toupper(substr(s,1,1))
gmap <- c(B="BW", C="CBY", J="JM", N="NLH", Z="ZX", K="KLS")
comp <- ifelse(grepl("[Ff]$|非根际|NR", s), "非根际", "根际")
garden <- gmap[g1]
type <- ifelse(garden %in% c("BW","JM","KLS"), "古树", "栽培型")
ok <- !is.na(garden); A <- A[,ok]; garden <- garden[ok]; comp <- comp[ok]; type <- type[ok]
cat(sprintf("样本 %d | 园分布: %s\n", ncol(A), paste(names(table(garden)), table(garden), sep="=", collapse=" ")))
bc <- vegdist(t(A), method="bray")
NP <- 199

run_pm <- function(gv){
  ty <- ifelse(gv %in% c("BW","JM","KLS"), "古树", "栽培型")
  md <- data.frame(garden=gv, type=ty)
  a1 <- adonis2(bc ~ garden, data=md, permutations=NP, by="terms")
  a2 <- adonis2(bc ~ type,   data=md, permutations=NP, by="terms")
  c(g_r2=a1$R2[1], g_p=a1$`Pr(>F)`[1], t_r2=a2$R2[1], t_p=a2$`Pr(>F)`[1]) }

b <- run_pm(garden)
cat(sprintf("\n=== 基线 ===\n园效应 R²=%.3f p=%.3f | 古树vs栽培型 R²=%.3f p=%.3f\n", b["g_r2"],b["g_p"],b["t_r2"],b["t_p"]))

mis <- function(gv, k, cross){
  ag <- c("BW","JM","KLS"); cg <- c("CBY","NLH","ZX")
  if(cross){ g1<-sample(ag,1); g2<-sample(cg,1) } else { pool<-if(runif(1)<.5) ag else cg; gg<-sample(pool,2); g1<-gg[1]; g2<-gg[2] }
  i1<-which(gv==g1); i2<-which(gv==g2); k<-min(k,length(i1),length(i2))
  s1<-sample(i1,k); s2<-sample(i2,k); gv[s1]<-g2; gv[s2]<-g1; gv }

REPS <- 30
cat(sprintf("\n=== 错配压力测试 (每格 %d 次;k=两园各换走 k 个样本) ===\n", REPS))
cat(sprintf("%-4s %-8s %10s %10s %12s %12s\n","k","错配","园R²中位","园p<0.05","树龄R²中位","树龄p<0.05"))
out <- list()
for(k in c(2,5,10)) for(cross in c(FALSE,TRUE)){
  v <- t(replicate(REPS, run_pm(mis(garden,k,cross))))
  out[[paste0("k",k,ifelse(cross,"_cross","_within"))]] <- v
  cat(sprintf("%-4d %-8s %10.3f %9.0f%% %12.3f %11.0f%%\n", k, ifelse(cross,"跨类型","同类型"),
      median(v[,"g_r2"]), 100*mean(v[,"g_p"]<0.05), median(v[,"t_r2"]), 100*mean(v[,"t_p"]<0.05))) }
saveRDS(list(base=b, sim=out), file.path(Sys.getenv("DATA_DIR", "."), "analysis/04_metagenome/mag_misassign_stress.rds"))
cat("\n结果已存 mag_misassign_stress.rds\n")
