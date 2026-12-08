# 2026-11-14 完整互换版：REASSIGN 加 KL7→K-田间树4；OUT 改到 75 号目录。其余逐字同原脚本。
#!/usr/bin/env Rscript
# ============================================================================
# 析因版:三种身份错误在【相同算子 + 相同剂量】下比较
#   成对模式是【双向交换完整身份行】(保持身份行多重集、树数恒 71、各标签边际分布),
#   而 inject_tree_only 是【单向覆盖】(制造重复身份、消灭原身份,观测树数从 71 降到中位 67)。
# 因此"跨类型 > 树号 > 同类型"的排序部分由算子预先决定,不能外推为字段破坏力层级。
# 本脚本把三条臂【全部改为双向交换】,只改变错误的【作用范围】:
#   A 跨类型园  交换两个【不同类型】园之间两样本的完整身份行
#   B 同类型园  交换两个【同类型】园之间
#   C 园内换树  交换【同一园内】两个不同树的样本的树标签
# 三者都保持:身份行多重集、观测树数、各标签边际分布 → 唯一变量是错误跨越的范围。
# 每次注入后用 stopifnot 断言不变量,使"算子已对齐"成为被验证的事实而非声称。
# 原剂量对齐说明保留如下:
# 剂量对齐验证 —— 三种错误模式在【相同的总错配样本数】下比较
# 起因(自查):v2/v2b 里 inject_pair 的 k 指"k 对"=改 2k 个样本,而 inject_tree_only 的 k 就是 k 个样本。
# 于是原表把"跨类型 k=3(改6样)"与"仅树号错 k=3(改3样)"并排比较,树号错那列是【半剂量】,
# 结论占了便宜。本脚本改用【总错配样本数 total = 2/4/6】统一驱动三种模式,消除该偏差。
# 原 v2 说明保留如下:
#  ① 【真 bug】v1 用 tg <- gv[match(trees, L$田间树)] 传播注入:一棵树有多个样本时,
#     整棵树的园标签被任取"第一个样本"的标签 → 注入未被忠实传播,还造出"一树两园"的
#     自相矛盾树(实测 k=1 平均 0.55 棵冲突)。v2 改为【交换完整身份行(园,树)】,
#     并在每次聚合前 stopifnot 断言"一棵树只能属于一个园"。
#  ② 【基因集不可比】v1 各档 filterByExpr 各算各的。v2 在【未注入基线】一次性确定
#     固定基因集,此后所有档位、所有剂量、所有重复共用。
#  ③ 【推断不当】v1 用 limma moderated t 的 FDR<0.05 作为"命中"。但 6 个园做二分组,
#     穷举置换 choose(6,3)=20,双侧含观测分配及其互补 → 【精确 p 下限 = 0.10】,
#     任何基因都不可能达到 FDR<0.05。v2 主推断改为园级穷举精确置换,读数改为
#     效应偏移/符号翻转/排名稳定性/极端集召回,而不是"显著性存活"。
#  ④ 【重复数不足】v1 REPS=10/20 → v2 REPS=300,并报告蒙特卡洛误差与分位区间。
#  ⑤ 【错误类型未拆开】v1 只做"跨类型园对调"。v2 分三种错误模式,回答"错在哪个
#     身份字段才致命":跨类型园对调 / 同类型园对调 / 仅树号错(园不变)。
#  ⑥ 【无零模型校准】v2 增加园级标签置换的零模型,报告经验 I 型错误。
#  ⑦ 【无影响分析】v2 增加 leave-one-garden-out。
# 结论口径:本脚本【不用于】证明"独立单位数是根因"(该因果命题不可识别,已撤回),
#          只量化"在本项目这一 3v3 园设计下,身份误差把结论推动了多远"。
# ============================================================================
suppressMessages({library(edgeR); library(limma)})
set.seed(20260725)
OUT <- file.path(Sys.getenv("DATA_DIR", "."), "project/_analysis/75_A1_series_full_swap_20261114/out")
ANCIENT <- c("困鹿山","景迈","邦崴")
FT_V4 <- file.path(Sys.getenv("DATA_DIR", "."), "metadata/冻结映射表_canonical_v4_20260718.csv")
REASSIGN <- c(BL3="B-田间树2", KL9="K-田间树2", KL7="K-田间树4")

## ---------- 数据装载(与 v8 主分析同源) ----------
cnt <- read.delim(file.path(Sys.getenv("DATA_DIR", "."), "analysis/02_transcriptome_zijuan/counts_all_90leaf.txt"),
                  comment.char="#", check.names=FALSE)
rownames(cnt) <- cnt$Geneid
mat <- as.matrix(cnt[,-(1:6)]); colnames(mat) <- sub("\\.sorted\\.bam$","",basename(colnames(mat)))
brg <- read.csv(file.path(Sys.getenv("DATA_DIR", "."), "sample_ids/03_vendor_delivery_manifests/R2306桥接表_由MyPassport文件夹名解出_20260716.csv"),
                stringsAsFactors=FALSE, fileEncoding="UTF-8")
r2m <- setNames(brg$原始采样编号, brg$华大交付名)
colnames(mat) <- ifelse(colnames(mat) %in% names(r2m), r2m[colnames(mat)], colnames(mat))
m  <- read.csv(FT_V4, fileEncoding="UTF-8-BOM", stringsAsFactors=FALSE)
ft <- readRDS(file.path(Sys.getenv("DATA_DIR", "."), "analysis/chain_audit/field_tree.rds"))
field_map <- setNames(ft$field$田间树, ft$field$采样号)
is_leafrna <- m$组学=="转录组" & m$组织=="叶" & m$原始样本ID %in% colnames(mat)
L <- m[is_leafrna & m$纳排状态=="纳入", ]
tr <- field_map[L$原始样本ID]
for(s in names(REASSIGN)) if(s %in% L$原始样本ID) tr[L$原始样本ID==s] <- REASSIGN[s]
L$田间树 <- tr; L <- L[!is.na(L$田间树),]
SUB <- mat[, L$原始样本ID, drop=FALSE]

meta0 <- data.frame(sample=L$原始样本ID, garden=L$园, tree=L$田间树, stringsAsFactors=FALSE)
cat(sprintf("样本 %d  园 %d  树 %d\n", nrow(meta0), length(unique(meta0$garden)), length(unique(meta0$tree))))
tb <- table(table(meta0$tree))
cat("每棵树的样本数分布:", paste(sprintf("%s样本×%d棵", names(tb), as.integer(tb)), collapse=" "), "\n")

type_of <- function(g) factor(ifelse(g %in% ANCIENT,"古树","栽培型"), levels=c("栽培型","古树"))

## ---------- 注入:交换【完整身份行】,而不是只改园 ----------
inject_pair <- function(md, k, cross=TRUE){
  ag <- intersect(unique(md$garden), ANCIENT); cg <- setdiff(unique(md$garden), ANCIENT)
  if(cross){ g1 <- sample(ag,1); g2 <- sample(cg,1) }
  else { pool <- if(runif(1)<0.5) ag else cg; gs <- sample(pool,2); g1 <- gs[1]; g2 <- gs[2] }
  i1 <- which(md$garden==g1); i2 <- which(md$garden==g2)
  # 请求 k=100 时实际只换 14 对,外部却仍按 k=100 记账。改为显式报错,绝不静默降级。
  if(k > min(length(i1), length(i2)))
    stop(sprintf("请求 k=%d 超过园 %s(%d 样)或 %s(%d 样)的可用样本数 —— 拒绝静默削减,请降低剂量",
                 k, g1, length(i1), g2, length(i2)), call.=FALSE)
  s1 <- sample(i1,k); s2 <- sample(i2,k)
  tmp <- md[s1, c("garden","tree")]
  md[s1, c("garden","tree")] <- md[s2, c("garden","tree")]
  md[s2, c("garden","tree")] <- tmp
  md
}
inject_tree_swap <- function(md, k){   # C:园内换树 —— 【双向交换】,与 A/B 同算子
  # 在同一园内挑 k 对分属不同树的样本,交换其 tree 标签。
  # 双向交换保证:树数不变、tree 标签的边际分布不变、身份行多重集不变。
  gs <- unique(md$garden)
  need <- k; guard <- 0
  while(need > 0 && guard < 200){
    guard <- guard + 1
    g <- sample(gs, 1); idx <- which(md$garden == g)
    if(length(idx) < 2) next
    p <- sample(idx, 2)
    if(md$tree[p[1]] == md$tree[p[2]]) next       # 同树交换等于没换
    tmp <- md$tree[p[1]]; md$tree[p[1]] <- md$tree[p[2]]; md$tree[p[2]] <- tmp
    need <- need - 1
  }
  md
}

# ---- 不变量断言:让"三条臂算子已对齐"成为被验证的事实 ----
INV0 <- NULL
check_inv <- function(md, tag){
  # R 的 stopifnot 具名参数必须是字面量,不能用 sprintf 结果 → 改用显式 if + stop
  if(is.null(INV0)) INV0 <<- list(ntree=length(unique(meta0$tree)),
                                  rows=sort(paste(meta0$garden, meta0$tree)))
  if(!identical(length(unique(md$tree)), INV0$ntree))
    stop(sprintf("[%s] 观测树数由 %d 变为 %d —— 算子未对齐,不可用于跨臂比较",
                 tag, INV0$ntree, length(unique(md$tree))), call.=FALSE)
  if(!identical(sort(paste(md$garden, md$tree)), INV0$rows))
    stop(sprintf("[%s] 身份行多重集被改变 —— 算子未对齐,不可用于跨臂比较", tag), call.=FALSE)
  md
}

## ---------- 聚合:样本→树→园均值(带一树一园断言) ----------
tree_counts <- function(md){
  ng <- tapply(md$garden, md$tree, function(x) length(unique(x)))
  stopifnot(all(ng==1L))                      # 一棵观测树只能属于一个园,否则立即报错
  trees <- unique(md$tree)
  tc <- sapply(trees, function(t) rowSums(SUB[, md$sample[md$tree==t], drop=FALSE]))
  colnames(tc) <- trees
  list(counts=tc, garden=md$garden[match(trees, md$tree)])
}
x0 <- tree_counts(meta0)
y0 <- DGEList(x0$counts)
# 固定基因集用 v8 主分析口径 filterByExpr(y)(不带 group),保证与"39个命中"可比。
# 敏感性:改用 filterByExpr(y, group=类型) 会得到 28,511 基因(完全包含本集)且 FDR<0.05 命中=0,
# 即那 39 个命中全靠过滤口径撑着 —— 见 过滤口径敏感性_20260725.log,已写入报告 §5。
keep_fixed <- suppressWarnings(filterByExpr(y0))
genes_fixed <- rownames(x0$counts)[keep_fixed]
cat(sprintf("固定基因集(基线一次性确定,全程共用): %d 个\n", length(genes_fixed)))

garden_matrix <- function(md){
  x <- tree_counts(md)
  y <- suppressMessages(calcNormFactors(DGEList(x$counts[genes_fixed,,drop=FALSE])))
  lc <- cpm(y, log=TRUE, prior.count=2)
  gs <- unique(x$garden)
  gm <- sapply(gs, function(g) rowMeans(lc[, x$garden==g, drop=FALSE])); colnames(gm) <- gs
  gm
}

## ---------- 主推断:园级穷举精确置换(choose(6,3)=20 → 精确 p 下限 0.10) ----------
ASSIGN <- NULL
exact_garden_test <- function(gm){
  gs <- colnames(gm); obs <- gs %in% ANCIENT
  logFC <- rowMeans(gm[,obs,drop=FALSE]) - rowMeans(gm[,!obs,drop=FALSE])
  if(is.null(ASSIGN)) ASSIGN <<- combn(seq_along(gs), sum(obs))
  ps <- vapply(seq_len(ncol(ASSIGN)), function(j){
    ing <- seq_along(gs) %in% ASSIGN[,j]
    rowMeans(gm[,ing,drop=FALSE]) - rowMeans(gm[,!ing,drop=FALSE])
  }, numeric(nrow(gm)))
  p <- rowMeans(abs(ps) >= abs(logFC) - 1e-12)
  data.frame(gene=rownames(gm), logFC=logFC, P=p, row.names=NULL)
}

base <- exact_garden_test(garden_matrix(meta0))
PMIN <- min(base$P)
ext0 <- base$gene[base$P <= PMIN + 1e-12]
ord0 <- base$gene[order(-abs(base$logFC))]
cat(sprintf("\n=== 基线(园级穷举精确置换) ===\n置换数 %d;精确 p 下限 = %.3f\n极端集(p 达下限)基因数 = %d\n",
            ncol(ASSIGN), PMIN, length(ext0)))
cat(sprintf("对照:limma moderated t 在同一固定基因集上的 FDR<0.05 命中 = %d\n",
    { g <- garden_matrix(meta0); ty <- type_of(colnames(g))
      sum(topTable(eBayes(lmFit(g, model.matrix(~ty))), coef=2, number=Inf, sort.by="none")$adj.P.Val < 0.05) }))

## ---------- 压力测试 ----------
# 弃用"极端集召回"作为主指标:基线极端集 5,655/24,383 = 23.2% 的全部基因,
# 这么大的二值集合,召回率主要反映宽泛集合成员资格,区分力有限
# (同等大小随机集合的期望 Jaccard 约 0.131)。改用排名相关 + 多个 top-N + 分层符号一致率。
BASE_ABS <- NULL; ORD_BASE <- NULL; STRAT <- NULL
metrics <- function(md){
  z <- exact_garden_test(garden_matrix(md))
  if(is.null(BASE_ABS)){
    BASE_ABS <<- abs(base$logFC)
    ORD_BASE  <<- base$gene[order(-BASE_ABS)]
    # 按基线 |logFC| 分层:前 10% / 中间 / 后 50%,避免大量近零基因主导符号翻转率
    q <- quantile(BASE_ABS, c(.5,.9))
    STRAT <<- cut(BASE_ABS, c(-Inf, q[1], q[2], Inf), labels=c("低50%","中40%","高10%"))
  }
  ordz <- z$gene[order(-abs(z$logFC))]
  topN <- function(n) length(intersect(head(ORD_BASE,n), head(ordz,n)))/n
  sgn  <- sign(base$logFC) != sign(z$logFC)
  d    <- z$logFC - base$logFC              # 逐基因效应改变量
  ad   <- abs(d)
  rel  <- ad / pmax(BASE_ABS, 0.05)          # 相对基线 margin(下限 0.05 防除零放大)
  c(effect_cor     = cor(base$logFC, z$logFC),
    rank_spearman  = suppressWarnings(cor(base$logFC, z$logFC, method="spearman")),
    effect_rmse    = sqrt(mean(d^2)),
    dlfc_med       = median(ad),             # |ΔlogFC| 中位
    dlfc_p90       = unname(quantile(ad,.90)),
    dlfc_p99       = unname(quantile(ad,.99)),
    rel_med        = median(rel),            # ΔlogFC 相对基线 margin
    rel_p90        = unname(quantile(rel,.90)),
    cross_0p5      = mean(ad > 0.5),         # 跨越实质效应阈值 δ 的基因比例
    cross_1p0      = mean(ad > 1.0),
    hi10_cross_0p5 = mean(ad[STRAT=="高10%"] > 0.5),
    sign_flip_all  = mean(sgn),
    sign_flip_hi10 = mean(sgn[STRAT=="高10%"]),
    sign_flip_lo50 = mean(sgn[STRAT=="低50%"]),
    top50          = topN(50),  top100 = topN(100),
    top500         = topN(500), top1000 = topN(1000))
}

REPS <- as.integer(Sys.getenv("REPS","300"))
KS <- c(2L,4L,6L)   # 总错配样本数(不是"对数")
# 按【总错配样本数 total】统一驱动:成对模式 total=2k(故 k=total/2),树号模式 total=k
# 三条臂同为双向交换,剂量同为"总改动样本数"(每对改动 2 个样本 → k = total/2)
MODES <- list(跨类型园对调=function(total) check_inv(inject_pair(meta0, total %/% 2L, TRUE),  "跨类型"),
              同类型园对调=function(total) check_inv(inject_pair(meta0, total %/% 2L, FALSE), "同类型"),
              园内换树    =function(total) check_inv(inject_tree_swap(meta0, total %/% 2L),   "园内换树"))
cat(sprintf("\n=== 析因压力测试:每格 %d 次重复;三条臂同为双向交换,剂量 = 总改动【样本】数 ===\n", REPS))
res <- list()
for(mn in names(MODES)){
  cat(sprintf("\n-- 错误模式:%s --\n%-3s %10s %10s %10s %10s %10s %10s\n",
      mn,"总错样","排名相关","|Δlfc|p90","相对margin p90","跨0.5比例","高10%跨0.5","top50"))
  for(k in KS){
    v <- t(replicate(REPS, metrics(MODES[[mn]](k))))
    res[[paste(mn,k)]] <- v
    q <- function(col) sprintf("%.3f[%.3f,%.3f]", median(v[,col]),
                               quantile(v[,col],.05), quantile(v[,col],.95))
    cat(sprintf("%-3d %10s %10s %10s %10s %10s %10s\n", k,
        q("rank_spearman"), q("dlfc_p90"), q("rel_p90"),
        q("cross_0p5"), q("hi10_cross_0p5"), q("top50")))
  }
}

## ---------- 零模型校准:园级置换类型标签 ----------
cat("\n=== 零模型校准(园级置换类型标签,应无系统性极端集) ===\n")
gm0 <- garden_matrix(meta0)
gs0 <- colnames(gm0)
nullv <- vapply(seq_len(ncol(ASSIGN)), function(j){
  obs <- seq_along(gs0) %in% ASSIGN[,j]
  lfc <- rowMeans(gm0[,obs,drop=FALSE]) - rowMeans(gm0[,!obs,drop=FALSE])
  ps <- vapply(seq_len(ncol(ASSIGN)), function(q){
    ing <- seq_along(gs0) %in% ASSIGN[,q]
    rowMeans(gm0[,ing,drop=FALSE]) - rowMeans(gm0[,!ing,drop=FALSE]) }, numeric(nrow(gm0)))
  sum(rowMeans(abs(ps) >= abs(lfc) - 1e-12) <= PMIN + 1e-12) }, numeric(1))
cat(sprintf("穷举全部 %d 种三园分配:极端集大小 中位 %.0f,范围 [%.0f, %.0f];真实分组 = %d\n",
            length(nullv), median(nullv), min(nullv), max(nullv), length(ext0)))
cat(sprintf("真实分组在 %d 种分配中的排名:第 %d 名(并列计);精确 p = %.3f\n",
            length(nullv), sum(nullv >= length(ext0)), mean(nullv >= length(ext0))))

## ---------- 影响分析:leave-one-garden-out ----------
cat("\n=== 影响分析:逐园留一 ===\n")
for(g in unique(meta0$garden)){
  md <- meta0[meta0$garden!=g,]
  gm <- garden_matrix(md); gs <- colnames(gm); obs <- gs %in% ANCIENT
  if(sum(obs)<2 || sum(!obs)<2){ cat(sprintf("  去掉 %s:剩余分组过小,跳过\n", g)); next }
  lfc <- rowMeans(gm[,obs,drop=FALSE]) - rowMeans(gm[,!obs,drop=FALSE])
  cat(sprintf("  去掉 %-6s:与全量效应相关 r=%.3f\n", g, cor(base$logFC, lfc)))
}

saveRDS(list(baseline=base, extreme0=ext0, pmin=PMIN, genes_fixed=genes_fixed,
             stress=res, null=nullv, reps=REPS),
        file.path(OUT,"a1_factorial_fields.rds"))
cat("\n完成。产物 a1_factorial_fields.rds\n")
