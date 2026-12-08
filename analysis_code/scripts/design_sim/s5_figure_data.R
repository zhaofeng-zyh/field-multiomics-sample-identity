#!/usr/bin/env Rscript
# D1 阶段 5：可直接进稿的图的**数据层**（不出图，只出 tidy 数据 + 面板定义）
D <- file.path(Sys.getenv("DATA_DIR", "."), "project/_analysis/31_design_requirement_sim_20260904")
source(file.path(D,"scripts/d1_core.R"))
rd <- function(f) read.delim(file.path(D,"out",f), check.names=FALSE)
out <- list()

## 面板 a：园数 vs 可分性（真实园穷举子集，零合成）
ex <- rd("q1_exact_subsets.tsv"); ex <- ex[ex$gardens!="ALL6(基线)",]
out$a <- data.frame(panel="a", x_name="G_gardens", x=ex$G, y_name="R2w", y=ex$R2w,
  group=ifelse(ex$has_zuxiang,"含近克隆园(祖祥)","不含近克隆园"),
  label=ex$gardens, n_tree=ex$n_tree, R2w_adj=ex$R2w_adj, rho_resid=ex$rho_resid,
  threshold=THR_SEP_MAIN, source="真实K子集(零合成)")

## 面板 b：机制 —— 真实 K 的 top-10 特征值按「园池 / 园内」拆分
me <- rd("q1_mechanism_eigen.tsv")
out$b <- data.frame(panel="b", x_name="eigen_rank", x=rep(me$rank,3), y_name="eigenvalue",
  y=c(me$eig_real, me$eig_pool, me$eig_within),
  group=rep(c("真实K","园池部分 ZMZ'","园内部分 blockdiag(R)"), each=nrow(me)),
  label=NA, n_tree=71, R2w_adj=NA, rho_resid=NA, threshold=NA, source="真实K确定性分解")

## 面板 c：跨园共享基因型热图（S × Gs → R2w），主臂 clone_b0
g2 <- rd("q2_shared_genotype_grid.tsv"); g2 <- g2[g2$arm=="clone_b0",]
out$c <- data.frame(panel="c", x_name="S_shared_genotypes", x=g2$S, y_name="Gs_gardens_per_genotype",
  y=g2$Gs, group="clone_b0", label=paste0("S",g2$S,"xG",g2$Gs),
  n_tree=g2$n_tree, R2w_adj=g2$R2w_adj_med, rho_resid=g2$rho_resid_med,
  threshold=THR_SEP_MAIN, source="真实K71+共享克隆(PSD严格)",
  z_R2w_med=g2$R2w_med, z_R2w_lo=g2$R2w_lo, z_R2w_up=g2$R2w_up,
  z_maxPC_R2=g2$maxR2_med, n_plants=g2$n_shared_plants)

## 面板 d：样本量 × 每树重复 → 功效
q3f <- file.path(D,"out/q3_sample_size_power.tsv")
if (file.exists(q3f)) { q3 <- rd("q3_sample_size_power.tsv")
  out$d <- data.frame(panel="d", x_name="n_obs", x=q3$n_obs, y_name="power_wald", y=q3$power_wald,
    group=paste0(q3$arm,"_reps",q3$reps,"_v",q3$v_true), label=paste0("r",q3$r_layer,"S",q3$S),
    n_tree=q3$n_tree, R2w_adj=NA, rho_resid=NA, threshold=POWER_TARGET,
    source="分层族(r=1 还原真实K，误差-0.0029)",
    y_lo=q3$power_wald_lo, y_up=q3$power_wald_up, power_lrt=q3$power_lrt,
    y9_rate=q3$y9_rate, R2w=q3$R2w, maxR2=q3$maxR2) }

for (k in names(out)) write.table(out[[k]], file.path(D,"out",paste0("figdata_panel_",k,".tsv")),
                                  sep="\t", quote=FALSE, row.names=FALSE)
writeLines(c(
"# D1 图数据层 —— 面板定义（供作图者直接使用；本任务只交数据层，不出图）",
"",
"| 面板 | 建议图型 | x | y | 分组 | 阈值线 | 数据来源 |",
"|---|---|---|---|---|---|---|",
"| a | 散点 + 中位折线 | 园数 G (2–6) | 方差加权 R²(top5) | 含/不含近克隆园 | R²=0.70（方法学 v1.1 L132「可分」界） | 真实 K 的 57 个园子集，**零合成** |",
"| b | 分组柱状（对数纵轴） | 特征值序号 1–10 | 特征值 | 真实K / 园池 ZMZ' / 园内 blockdiag(R) | — | 真实 K 的确定性分解 |",
"| c | 热图 | 共享基因型数 S | 每基因型入园数 Gs | 色标=R²_w 中位；等值线 0.70 | R²=0.70 | 真实 K71 + 共享克隆（PSD 严格，投影=0） |",
"| d | 功效曲线（每 reps 一条） | 总观测数 n_obs | 功效（Wald，带 Wilson CI） | reps×效应量×臂 | 功效=0.80 | 分层族（r=1 还原真实 K，R²_w 误差 −0.0029） |",
"",
"注 1：面板 a 的横轴**不是**「需要多少园」的答案曲线——真实子集里 R²_w 随 G **上升**（Spearman +0.583）。",
"注 2：面板 c 同时给 `z_maxPC_R2`（最严读法：前 5 个 PC 的最大 R²），两种读法的等值线应同时画。",
"注 3：面板 d 的 `power_lrt` 必须与 Wald 并画——本实现的 Wald SE 比 sommer 小 3–23%（见增补 A1）。"),
file.path(D,"out/figdata_README.md"))
cat("[代码统计|可信] 图数据层完成：", paste(names(out),collapse=","), "\n")
