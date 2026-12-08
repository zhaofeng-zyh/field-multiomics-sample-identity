# QLF 对 limma 39 个命中的原始证据 + 全 20 种三园分配的零模型校准
# 目的:区分「QLF 无检出力」与「limma 反保守」两种解释
# 产物: a1_qlf_evidence.rds / .log   —— 落持久实盘,勿移入缓存
suppressMessages({library(edgeR); library(limma)})
set.seed(20260725)
ANCIENT <- c("困鹿山","景迈","邦崴")
OUT <- file.path(Sys.getenv("DATA_DIR", "."), "project/_analysis/73_fig4_QLF_full_swap_20261114/out")

cnt <- read.delim(file.path(Sys.getenv("DATA_DIR", "."), "analysis/02_transcriptome_zijuan/counts_all_90leaf.txt"),
                  comment.char="#", check.names=FALSE)
rownames(cnt) <- cnt$Geneid
mat <- as.matrix(cnt[,-(1:6)]); colnames(mat) <- sub("\\.sorted\\.bam$","",basename(colnames(mat)))
brg <- read.csv(file.path(Sys.getenv("DATA_DIR", "."), "sample_ids/03_vendor_delivery_manifests/R2306桥接表_由MyPassport文件夹名解出_20260716.csv"),
                stringsAsFactors=FALSE, fileEncoding="UTF-8")
r2m <- setNames(brg$原始采样编号, brg$华大交付名)
colnames(mat) <- ifelse(colnames(mat) %in% names(r2m), r2m[colnames(mat)], colnames(mat))

m  <- read.csv(file.path(Sys.getenv("DATA_DIR", "."), "metadata/冻结映射表_canonical_v4_20260718.csv"),
               fileEncoding="UTF-8-BOM", stringsAsFactors=FALSE)
ft <- readRDS(file.path(Sys.getenv("DATA_DIR", "."), "analysis/chain_audit/field_tree.rds"))
fmap <- setNames(ft$field$田间树, ft$field$采样号)
L <- m[m$组学=="转录组" & m$组织=="叶" & m$原始样本ID %in% colnames(mat) & m$纳排状态=="纳入",]
L$田间树 <- fmap[L$原始样本ID]; L <- L[!is.na(L$田间树),]
for(s in c("BL3","KL9")) L$田间树[L$原始样本ID==s] <- c(BL3="B-田间树2", KL9="K-田间树2")[s]
stopifnot(L$田间树[L$原始样本ID=="KL7"]=="K-田间树2"); L$田间树[L$原始样本ID=="KL7"] <- "K-田间树4"   # 2026-11-14 完整互换版
stopifnot(nrow(L)==90)

trees <- unique(L$田间树)
tc0 <- sapply(trees, function(t) rowSums(mat[, L$原始样本ID[L$田间树==t], drop=FALSE])); colnames(tc0) <- trees
tg  <- L$园[match(trees, L$田间树)]
stopifnot(length(trees)==71, length(unique(tg))==6)
keep <- suppressWarnings(filterByExpr(DGEList(tc0))); tc <- tc0[keep,,drop=FALSE]
gs <- unique(tg)

# ---- 园级聚合:limma 用 logCPM 均值,QLF 用计数求和(各自的原生尺度) ----
y  <- suppressMessages(calcNormFactors(DGEList(tc))); lc <- cpm(y, log=TRUE, prior.count=2)
gm <- sapply(gs, function(g) rowMeans(lc[, tg==g, drop=FALSE])); colnames(gm) <- gs
gc <- sapply(gs, function(g) rowSums(tc[, tg==g, drop=FALSE]));  colnames(gc) <- gs
NG <- nrow(gm)

fit_both <- function(anc){          # anc = 被当作"古树"的三个园
  tt  <- factor(ifelse(gs %in% anc, "古树", "栽培型"), levels=c("栽培型","古树"))
  des <- model.matrix(~tt)
  lim <- topTable(eBayes(lmFit(gm, des)), coef=2, number=Inf, sort.by="none")
  yq  <- suppressMessages(calcNormFactors(DGEList(gc)))
  yq  <- suppressMessages(estimateDisp(yq, des))
  qlf <- topTags(glmQLFTest(glmQLFit(yq, des), coef=2), n=Inf, sort.by="none")$table
  list(lim=lim, qlf=qlf)
}

cat("=== 观测分配 ===\n")
obs <- fit_both(ANCIENT)
hit <- rownames(gm)[obs$lim$adj.P.Val < 0.05]
idx <- match(hit, rownames(obs$qlf))
rk  <- rank(obs$qlf$PValue)[idx]
cat(sprintf("limma FDR<0.05 命中 = %d 个;基因总数 = %d\n", length(hit), NG))
cat(sprintf("QLF 对这些基因:原始p 中位 %.4g / 最小 %.3g / 最大 %.3g\n",
            median(obs$qlf$PValue[idx]), min(obs$qlf$PValue[idx]), max(obs$qlf$PValue[idx])))
cat(sprintf("QLF 排名:中位第 %.0f 名(前 %.2f%%),最好第 %.0f,最差第 %.0f\n",
            median(rk), 100*median(rk)/NG, min(rk), max(rk)))
cat(sprintf("QLF 全局最小 FDR = %.4f(阈值 0.05 → 未过);全局最小 p = %.3g\n",
            min(obs$qlf$FDR), min(obs$qlf$PValue)))
cat(sprintf("logFC 方向一致率(limma vs QLF,这些基因) = %.1f%%\n",
            100*mean(sign(obs$lim$logFC[match(hit, rownames(obs$lim))]) == sign(obs$qlf$logFC[idx]))))
cat(sprintf("全基因组 logFC 秩相关(Spearman) = %.4f\n",
            cor(obs$lim$logFC, obs$qlf$logFC[match(rownames(obs$lim), rownames(obs$qlf))], method="spearman")))
n05_obs <- sum(obs$qlf$PValue < 0.05)
cat(sprintf("QLF 原始 p<0.05 基因数 = %d(期望 %.0f,倍数 %.2f)\n", n05_obs, 0.05*NG, n05_obs/(0.05*NG)))

# ---- 零模型:全部 choose(6,3)=20 种三园分配 ----
cat("\n=== 零模型校准:全 20 种三园分配 ===\n")
combs <- combn(gs, 3, simplify=FALSE)
res <- lapply(seq_along(combs), function(i){
  a <- combs[[i]]; f <- fit_both(a)
  data.frame(i=i, anc=paste(a, collapse="+"),
             is_obs = setequal(a, ANCIENT),
             lim_hit = sum(f$lim$adj.P.Val < 0.05),
             lim_minFDR = min(f$lim$adj.P.Val),
             qlf_minFDR = min(f$qlf$FDR),
             qlf_n05 = sum(f$qlf$PValue < 0.05),
             qlf_minP = min(f$qlf$PValue),
             stringsAsFactors=FALSE)
})
res <- do.call(rbind, res)
res <- res[order(res$qlf_n05, decreasing=TRUE),]
print(res, row.names=FALSE, digits=4)

o <- res[res$is_obs,]
nl <- res[!res$is_obs,]
cat(sprintf("\n观测分配 QLF p<0.05 计数 = %d;非观测 19 种:中位 %.0f,范围 [%d, %d]\n",
            o$qlf_n05, median(nl$qlf_n05), min(nl$qlf_n05), max(nl$qlf_n05)))
cat(sprintf("观测在 20 种里的排名(按 qlf_n05 降序)= 第 %d 名\n", which(res$is_obs)))
cat(sprintf("非观测里 qlf_n05 超过期望 2 倍(>%.0f)的有 %d/19 种\n", 2*0.05*NG, sum(nl$qlf_n05 > 2*0.05*NG)))
cat(sprintf("观测 QLF 最小 FDR = %.4f;非观测中位 %.4f,最小 %.4f\n",
            o$qlf_minFDR, median(nl$qlf_minFDR), min(nl$qlf_minFDR)))
cat(sprintf("\n注:20 种分配为 10 对互补,方向对称 → 独立对比数为 10,观测占 1,\n"))
cat(sprintf("    故精确 p 下限仍为 2/20 = 0.10,本节只构成秩证据,不能作 I 型错误率校准。\n"))

saveRDS(list(obs=obs, hit=hit, qlf_rank=rk, null=res, NG=NG),
        file.path(OUT, "a1_qlf_evidence.rds"))
cat("\n完成。产物 a1_qlf_evidence.rds\n")
